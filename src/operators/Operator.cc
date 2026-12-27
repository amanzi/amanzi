/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Konstantin Lipnikov (lipnikov@lanl.gov)
           Ethan Coon (ecoon@lanl.gov)
*/

/*
  Operators

*/

#include <sstream>
#include <typeinfo>

// TPLs
#include "EpetraExt_RowMatrixOut.h"
#include "Epetra_CrsGraph.h"
#include "Epetra_Export.h"
#include "Epetra_FECrsGraph.h"
#include "Epetra_Map.h"
#include "Epetra_Vector.h"

// Amanzi
#include "dbc.hh"
#include "DenseVector.hh"
#include "MatrixFE.hh"
#include "SuperMap.hh"
#include "InverseFactory.hh"

// Operators
#include "Op.hh"
#include "Op_Cell_Cell.hh"
#include "Op_Cell_Edge.hh"
#include "Op_Cell_FaceCell.hh"
#include "Op_Cell_Face.hh"
#include "Op_Cell_Node.hh"
#include "Op_Cell_Schema.hh"
#include "Op_Diagonal.hh"
#include "Op_Edge_Edge.hh"
#include "Op_Face_Cell.hh"
#include "Op_Face_CellBndFace.hh"
#include "Op_Face_Face.hh"
#include "Op_Face_Schema.hh"
#include "Op_Node_Node.hh"
#include "Op_Node_Schema.hh"
#include "Op_SurfaceCell_SurfaceCell.hh"
#include "Op_SurfaceFace_SurfaceCell.hh"
#include "Op_MeshInjection.hh"
#include "Operator.hh"
#include "OperatorDefs.hh"
#include "OperatorUtils.hh"

#define TEST_MAPS 0

namespace Amanzi {
namespace Operators {

/* ******************************************************************
* Deprecated constructor: still supported for compatability
****************************************************************** */
Operator::Operator(const Teuchos::RCP<const CompositeVectorSpace>& cvs,
                   Teuchos::ParameterList plist,
                   int schema)
  : cvs_row_(cvs),
    cvs_col_(cvs),
    plist_(std::move(plist)),
    num_colors_(0),
    coloring_(Teuchos::null),
    inverse_pars_set_(false),
    initialize_complete_(false),
    compute_complete_(false),
    assembly_complete_(false),
    structure_locked_(false),
    schema_row_(schema),
    schema_col_(schema),
    shift_(0.0),
    shift_min_(0.0)
{
  mesh_ = cvs_col_->Mesh();
  rhs_ = Teuchos::rcp(new CompositeVector(*cvs_row_, true));

  ncells_owned =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::CELL, AmanziMesh::Parallel_kind::OWNED);
  nfaces_owned =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::FACE, AmanziMesh::Parallel_kind::OWNED);
  nnodes_owned =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::NODE, AmanziMesh::Parallel_kind::OWNED);

  ncells_wghost =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::CELL, AmanziMesh::Parallel_kind::ALL);
  nfaces_wghost =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::FACE, AmanziMesh::Parallel_kind::ALL);
  nnodes_wghost =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::NODE, AmanziMesh::Parallel_kind::ALL);

  if (mesh_->hasEdges()) {
    nedges_owned =
      mesh_->getNumEntities(AmanziMesh::Entity_kind::EDGE, AmanziMesh::Parallel_kind::OWNED);
    nedges_wghost =
      mesh_->getNumEntities(AmanziMesh::Entity_kind::EDGE, AmanziMesh::Parallel_kind::ALL);
  } else {
    nedges_owned = 0;
    nedges_wghost = 0;
  }

  vo_ = Teuchos::rcp(new VerboseObject("Operator", plist_));
  shift_ = plist_.get<double>("diagonal shift", 0.0);
  shift_min_ = plist_.get<double>("diagonal shift minimum", 0.0);

  apply_calls_ = 0;

  if (plist_.isSublist("inverse")) {
    auto& inv_list = plist_.sublist("inverse");
    AmanziSolvers::setMakeOneIterationCriteria(inv_list);
    set_inverse_parameters(inv_list);
  }
}


/* ******************************************************************
* New default constructor for general (rectangular) operator.
* Code of two constructors can be optimized.
****************************************************************** */
Operator::Operator(const Teuchos::RCP<const CompositeVectorSpace>& cvs_row,
                   const Teuchos::RCP<const CompositeVectorSpace>& cvs_col,
                   Teuchos::ParameterList plist,
                   const Schema& schema_row,
                   const Schema& schema_col)
  : cvs_row_(cvs_row),
    cvs_col_(cvs_col),
    plist_(std::move(plist)),
    num_colors_(0),
    coloring_(Teuchos::null),
    inverse_pars_set_(false),
    initialize_complete_(false),
    compute_complete_(false),
    assembly_complete_(false),
    structure_locked_(false),
    schema_row_(schema_row),
    schema_col_(schema_col),
    shift_(0.0),
    shift_min_(0.0)
{
  mesh_ = cvs_col_->Mesh();
  rhs_ = Teuchos::rcp(new CompositeVector(*cvs_row_, true));

  ncells_owned =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::CELL, AmanziMesh::Parallel_kind::OWNED);
  nfaces_owned =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::FACE, AmanziMesh::Parallel_kind::OWNED);
  nnodes_owned =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::NODE, AmanziMesh::Parallel_kind::OWNED);

  ncells_wghost =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::CELL, AmanziMesh::Parallel_kind::ALL);
  nfaces_wghost =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::FACE, AmanziMesh::Parallel_kind::ALL);
  nnodes_wghost =
    mesh_->getNumEntities(AmanziMesh::Entity_kind::NODE, AmanziMesh::Parallel_kind::ALL);

  if (mesh_->hasEdges()) {
    nedges_owned =
      mesh_->getNumEntities(AmanziMesh::Entity_kind::EDGE, AmanziMesh::Parallel_kind::OWNED);
    nedges_wghost =
      mesh_->getNumEntities(AmanziMesh::Entity_kind::EDGE, AmanziMesh::Parallel_kind::ALL);
  } else {
    nedges_owned = 0;
    nedges_wghost = 0;
  }

  vo_ = Teuchos::rcp(new VerboseObject("Operator", plist_));
  shift_ = plist_.get<double>("diagonal shift", 0.0);
  shift_min_ = plist_.get<double>("diagonal shift minimum", 0.0);
  apply_calls_ = 0;
}


/* ******************************************************************
* Copy constructor duplicates plist_ (Operator owns it by value) and
* shares Ops and rhs_ with the original (shallow copy) -- callers may
* have already populated rhs_ (e.g. via AddAccumulationDelta/ApplyBCs)
* before cloning, and expect that data to carry over, just as they
* expect the Ops themselves to. Assembly/lock state (Amat_, smap_, A_,
* structure_locked_) is reset fresh by delegating to the general
* constructor.
****************************************************************** */
Operator::Operator(const Operator& other)
  : Operator(other.cvs_row_, other.cvs_col_, other.plist_, other.schema_row_, other.schema_col_)
{
  ops_ = other.ops_;
  rhs_ = other.rhs_;
  inv_plist_ = other.inv_plist_;
  inverse_pars_set_ = other.inverse_pars_set_;
}


/* ******************************************************************
* Init owned local operators.
****************************************************************** */
void
Operator::Init()
{
  rhs_->PutScalarMasterAndGhosted(0.0);
  int nops = ops_.size();
  for (int i = 0; i < nops; ++i) ops_[i]->Init();
  compute_complete_ = false;
  assembly_complete_ = false;
}


/* ******************************************************************
* Create structure of a global square matrix.
****************************************************************** */
void
Operator::SymbolicAssembleMatrix()
{
  // Create the supermap given a space (set of possible schemas) and a
  // specific schema (assumed/checked to be consistent with the space).
  if (!smap_.get() ) smap_ = createSuperMap(*cvs_col_);

  // create the graph
  int row_size = MaxRowSize(*mesh_, schema_col());
  Teuchos::RCP<GraphFE> graph =
    Teuchos::rcp(new GraphFE(smap_->Map(), smap_->GhostedMap(), smap_->GhostedMap(), row_size));

  // fill the graph
  SymbolicAssembleMatrix(*smap_, *graph, 0, 0);

  // Completing and optimizing the graphs
  int ierr = graph->FillComplete(smap_->Map(), smap_->Map());
  AMANZI_ASSERT(!ierr);

  // create global matrix
  Amat_ = Teuchos::rcp(new MatrixFE(graph));
  A_ = Amat_->Matrix();
  lockStructure();

  // invalidate later steps
  assembly_complete_ = false;
  compute_complete_ = false;
}


/* ******************************************************************
* Create structure of a global matrix.
****************************************************************** */
void
Operator::SymbolicAssembleMatrix(const SuperMap& map,
                                 GraphFE& graph,
                                 int my_block_row,
                                 int my_block_col) const
{
  Teuchos::OSTab tab = vo_->getOSTab();
  if (vo_->os_OK(Teuchos::VERB_EXTREME) ) *vo_->os() << "Symbolic Assembling..." << std::endl;

  // first of double dispatch via Visitor pattern
  for (auto& it : *this) {
    if (vo_->os_OK(Teuchos::VERB_EXTREME)
      ) *vo_->os() << "  op: " << it->schema_string << std::endl;
    it->SymbolicAssembleMatrixOp(this, map, graph, my_block_row, my_block_col);
  }
}


/* ******************************************************************
* Default visit method for symbolic assemble: Coupling
****************************************************************** */
void
Operator::SymbolicAssembleMatrixOp(const Op_Diagonal& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  AMANZI_ASSERT(cvs_col_->HasComponent(op.col_compname()));
  AMANZI_ASSERT(cvs_row_->HasComponent(op.row_compname()));

  const std::vector<int>& row_gids = map.GhostIndices(my_block_row, op.row_compname(), 0);
  const std::vector<int>& col_gids = map.GhostIndices(my_block_col, op.col_compname(), 0);

  const auto& col_lids = op.col_inds();
  const auto& row_lids = op.row_inds();

  std::vector<int> lid_r, lid_c;

  int ierr(0);
  for (int n = 0; n != col_lids.size(); ++n) {
    int ndofs = col_lids[n].size();

    lid_r.clear();
    lid_c.clear();

    for (int i = 0; i != ndofs; ++i) {
      lid_r.push_back(row_gids[row_lids[n][i]]);
      lid_c.push_back(col_gids[col_lids[n][i]]);
    }
    ierr |= graph.InsertMyIndices(ndofs, lid_r.data(), ndofs, lid_c.data());
  }
  AMANZI_ASSERT(!ierr);
}


/* ******************************************************************
* Populate matrix entries.
****************************************************************** */
void
Operator::AssembleMatrix()
{
  if (!structure_locked_) SymbolicAssembleMatrix();

  Amat_->PutScalar(0.);
  AssembleMatrix(*smap_, *Amat_, 0, 0);
  Amat_->FillComplete();

  if (shift_ != 0.0) {
    Amat_->DiagonalShift(shift_);
  } else if (shift_min_ != 0.0) {
    Amat_->DiagonalShiftMin(shift_min_);
  }

  // set flags
  assembly_complete_ = true;
  compute_complete_ = false;

  // std::stringstream filename_s2;
  // filename_s2 << "assembled_matrix" << 0 << ".txt";
  // EpetraExt::RowMatrixToMatlabFile(filename_s2.str().c_str(), *Amat_ ->Matrix());
  // throw("dumped matrix");
}


/* ******************************************************************
* Populates matrix entries.
****************************************************************** */
void
Operator::AssembleMatrix(const SuperMap& map,
                         MatrixFE& matrix,
                         int my_block_row,
                         int my_block_col) const
{
  if (vo_->os_OK(Teuchos::VERB_EXTREME)) {
    Teuchos::OSTab tab = vo_->getOSTab();
    *vo_->os() << "Assembling block " << my_block_row << "," << my_block_col << std::endl;
  }

  // first of double dispatch via Visitor pattern
  for (auto& it : *this) {
    if (vo_->os_OK(Teuchos::VERB_EXTREME)
      ) *vo_->os() << "  op: " << it->schema_string << std::endl;
    it->AssembleMatrixOp(this, map, matrix, my_block_row, my_block_col);
  }
}


/* ******************************************************************
* Default visit methods for assemble: Coupling
****************************************************************** */
void
Operator::AssembleMatrixOp(const Op_Diagonal& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  AMANZI_ASSERT(cvs_col_->HasComponent(op.col_compname()));
  AMANZI_ASSERT(cvs_row_->HasComponent(op.row_compname()));

  const std::vector<int>& row_gids = map.GhostIndices(my_block_row, op.row_compname(), 0);
  const std::vector<int>& col_gids = map.GhostIndices(my_block_col, op.col_compname(), 0);

  const auto& col_lids = op.col_inds();
  const auto& row_lids = op.row_inds();

  std::vector<int> lid_r, lid_c;

  int ierr(0);
  for (int n = 0; n != col_lids.size(); ++n) {
    int ndofs = col_lids[n].size();

    lid_r.clear();
    lid_c.clear();

    for (int i = 0; i != ndofs; ++i) {
      lid_r.push_back(row_gids[row_lids[n][i]]);
      lid_c.push_back(col_gids[col_lids[n][i]]);
    }

    ierr |= mat.SumIntoMyValues(lid_r.data(), lid_c.data(), op.matrices[n]);
  }
  AMANZI_ASSERT(!ierr);
}


/* ******************************************************************
* Linear algebra operations with matrices: r = f - A * u.
****************************************************************** */
int
Operator::ComputeResidual(const CompositeVector& u, CompositeVector& r, bool zero)
{
  int ierr;
  if (zero) {
    ierr = Apply(u, r);
  } else {
    ierr = Apply(u, r, -1.0);
  }
  r.Update(1.0, *rhs_, -1.0);
  return ierr;
}


/* ******************************************************************
* Linear algebra operations with matrices: r = A * u - f.
****************************************************************** */
int
Operator::ComputeNegativeResidual(const CompositeVector& u, CompositeVector& r, bool zero)
{
  int ierr;
  if (zero) {
    ierr = Apply(u, r);
  } else {
    ierr = Apply(u, r, 1.0);
  }

  r.Update(-1.0, *rhs_, 1.0);

  return ierr;
}


/* ******************************************************************
* Parallel matvec product Y = A * X.
******************************************************************* */
int
Operator::Apply(const CompositeVector& X, CompositeVector& Y, double scalar) const
{
#if TEST_MAPS
  AMANZI_ASSERT(DomainMap().SubsetOf(X.Map()));
  AMANZI_ASSERT(RangeMap().SubsetOf(Y.Map()));
#endif
  if (assembly_complete_) {
    if (shift_ != 0.0) {
      // shift_ != 0 implies a diagonal shift is being applied.  That diagonal
      // shift is done at assemble-time.  This is used to ensure that the
      // matrix is non-singular, which often happens with zero rows.  When it
      // is used to make the operator non-singular, the intent is to allow it
      // to be invertible, but not to change the meaning of the forward
      // operator.  Therefore we have to unshift the assembled matrix prior to
      // doing the forward apply.
      Amat_->DiagonalShift(-shift_);
      int ierr = ApplyAssembled(X, Y, scalar);
      Amat_->DiagonalShift(shift_);
      return ierr;
    } else if (shift_min_ != 0.0) {
      // A shift_min_ is lossy -- we cannot "unshift" it because we cannot know
      // what the original diagonal value was.  Therefore must use the
      // unassembled forward apply (or re-assemble without the shift_min).
      return ApplyUnassembled(X, Y, scalar);
    } else {
      return ApplyAssembled(X, Y, scalar);
    }
  } else {
    return ApplyUnassembled(X, Y, scalar);
  }
}


/* ******************************************************************
* Matvec product Y := s * Y + A * X
******************************************************************* */
int
Operator::ApplyUnassembled(const CompositeVector& X, CompositeVector& Y, double scalar) const
{
  X.ScatterMasterToGhosted();

  if (scalar == 0.0) {
    Y.PutScalarMasterAndGhosted(0.0);
  } else if (scalar == 1.0) {
    Y.PutScalarGhosted(0.0);
  } else {
    Y.Scale(scalar);
    Y.PutScalarGhosted(0.0);
  }

  apply_calls_++;
  for (auto& it : *this) it->ApplyMatrixFreeOp(this, X, Y);
  Y.GatherGhostedToMaster(Add);
  return 0;
}


/* ******************************************************************
* Parallel matvec product Y = A * X.
* This method is mainly for debugging! Matrix-free apply could better.
******************************************************************* */
int
Operator::ApplyAssembled(const CompositeVector& X, CompositeVector& Y, double scalar) const
{
  // initialize ghost elements
  if (scalar == 0.0) {
    Y.PutScalarMasterAndGhosted(0.0);
  } else if (scalar == 1.0) {
    Y.PutScalarGhosted(0.0);
  } else {
    Y.Scale(scalar);
    Y.PutScalarGhosted(0.0);
  }

  Epetra_Vector Xcopy(A_->DomainMap());
  Epetra_Vector Ycopy(A_->RangeMap());

  int ierr = copyToSuperVector(*smap_, X, Xcopy);
  ierr |= A_->Apply(Xcopy, Ycopy);
  ierr |= addFromSuperVector(*smap_, Ycopy, Y);

  if (ierr) {
    Errors::Message msg;
    msg << "Operators: ApplyAssemble failed.\n";
    Exceptions::amanzi_throw(msg);
  }

  apply_calls_++;
  return ierr;
}


/* ******************************************************************
* Parallel matvec product Y = A * X.
******************************************************************* */
int
Operator::ApplyInverse(const CompositeVector& X, CompositeVector& Y) const
{
  if (!compute_complete_) const_cast<Operator*>(this)->ComputeInverse();
#if TEST_MAPS
  AMANZI_ASSERT(DomainMap().SubsetOf(Y.Map()));
  AMANZI_ASSERT(RangeMap().SubsetOf(X.Map()));
#endif
  AMANZI_ASSERT(preconditioner_.get());
  return preconditioner_->ApplyInverse(X, Y);
}


/* ******************************************************************
* Defaultvisit method for apply
****************************************************************** */
int
Operator::ApplyMatrixFreeOp(const Op_Diagonal& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  AMANZI_ASSERT(cvs_col_->HasComponent(op.col_compname()));
  AMANZI_ASSERT(cvs_row_->HasComponent(op.row_compname()));

  const Epetra_MultiVector& Xf = *X.ViewComponent(op.col_compname(), true);
  Epetra_MultiVector& Yf = *Y.ViewComponent(op.row_compname(), true);

  const auto& col_lids = op.col_inds();
  const auto& row_lids = op.row_inds();

  for (int n = 0; n != col_lids.size(); ++n) {
    int ndofs = col_lids[n].size();
    AMANZI_ASSERT(ndofs == 1);

    Yf[0][row_lids[n][0]] += op.matrices[n](0, 0) * Xf[0][col_lids[n][0]];
  }
  return 0;
}

void
Operator::set_inverse_parameters(const std::string& prec_name, const Teuchos::ParameterList& plist)
{
  Teuchos::ParameterList inner_plist(plist.sublist(prec_name));
  set_inverse_parameters(inner_plist);
}

void
Operator::set_inverse_parameters(const std::string& prec_name,
                                 const Teuchos::ParameterList& prec_list,
                                 const std::string& iter_name,
                                 const Teuchos::ParameterList& iter_list,
                                 bool make_one_iteration)
{
  auto inv_plist = AmanziSolvers::mergePreconditionerSolverLists(
    prec_name, prec_list, iter_name, iter_list, make_one_iteration);
  inv_plist.setName(iter_name);
  set_inverse_parameters(inv_plist);
}


/* ******************************************************************
* Two-stage initialization of preconditioner, part 1.
* Create the preconditioner and set options. Symbolic assemble of
* operator's matrix must have been called.
****************************************************************** */
void
Operator::set_inverse_parameters(Teuchos::ParameterList& plist)
{
  // delay pc construction until we know we have structure and can create the
  // coloring.
  inv_plist_ = plist;
  inverse_pars_set_ = true;
  initialize_complete_ = false;
  compute_complete_ = false;
}

/* ******************************************************************
* Three-stage initialization of preconditioner, part 2.
* Set the preconditioner structure. Operator must have been
* given all Ops by now.
****************************************************************** */
void
Operator::InitializeInverse()
{
  if (!inverse_pars_set_) {
    Errors::Message msg("No inverse parameter list.  Provide a sublist \"inverse\" or ensure "
                        "set_inverse_parameters() is called.");
    msg << " In: " << typeid(*this).name() << "\n";
    Exceptions::amanzi_throw(msg);
  }

  smap_ = createSuperMap(DomainMap());

  // provide block ids for block strategies.
  if (inv_plist_.isParameter("preconditioning method") &&
      inv_plist_.get<std::string>("preconditioning method") == "boomer amg" &&
      inv_plist_.isSublist("boomer amg parameters") &&
      inv_plist_.sublist("boomer amg parameters").get<bool>("use block indices", false)) {
    if (coloring_ == Teuchos::null || num_colors_ == 0) {
      auto block_ids = smap_->BlockIndices();
      set_coloring(block_ids.first, block_ids.second);
    }
    inv_plist_.sublist("boomer amg parameters").set("number of unique block indices", num_colors_);
    inv_plist_.sublist("boomer amg parameters").set("block indices", coloring_);
  }
  preconditioner_ = AmanziSolvers::createInverse(inv_plist_, Teuchos::rcpFromRef(*this));
  preconditioner_->InitializeInverse(); // NOTE: calls this->SymbolicAssembleMatrix()
  initialize_complete_ = true;
  compute_complete_ = false;
}

void
Operator::ComputeInverse()
{
  if (!initialize_complete_) {
    InitializeInverse();
  }
  // assembly must be possible now
  AMANZI_ASSERT(preconditioner_.get());
  preconditioner_->ComputeInverse(); // NOTE: calls this->AssembleMatrix() if needed
  compute_complete_ = true;
}

/* ******************************************************************
* Update the RHS with this vector.
****************************************************************** */
void
Operator::UpdateRHS(const CompositeVector& source, bool volume_included)
{
  // A derived class should implement the volume factor
  if (!volume_included) AMANZI_ASSERT(false);

  for (auto& it : *rhs_) {
    if (source.HasComponent(it)) {
      rhs_->ViewComponent(it, false)->Update(1.0, *source.ViewComponent(it, false), 1.0);
    }
  }
}


/* ******************************************************************
* Rescale the local matrices via dispatch.
****************************************************************** */
void
Operator::Rescale(double scaling)
{
  for (auto& it : *this) it->Rescale(scaling);
  assembly_complete_ = false;
  compute_complete_ = false;
}


/* ******************************************************************
* Rescale the local matrices via dispatch.
****************************************************************** */
void
Operator::Rescale(const CompositeVector& scaling)
{
  scaling.ScatterMasterToGhosted();
  for (auto& it : *this) it->Rescale(scaling);
  assembly_complete_ = false;
  compute_complete_ = false;
}


/* ******************************************************************
* Rescale the local matrices for particular operator.
****************************************************************** */
void
Operator::Rescale(const CompositeVector& scaling, int iops)
{
  AMANZI_ASSERT(iops < ops_.size());
  scaling.ScatterMasterToGhosted();
  ops_[iops]->Rescale(scaling);
  assembly_complete_ = false;
  compute_complete_ = false;
}


/* ******************************************************************
* Check points allows us to revert boundary conditions, source terms,
* and accumulation terms. They are useful for operators with constant
* coefficients and varying boundary conditions, e.g. for modeling
* saturated flows.
****************************************************************** */
void
Operator::CreateCheckPoint()
{
  rhs_checkpoint_ = Teuchos::rcp(new CompositeVector(*rhs_));
}


void
Operator::RestoreCheckPoint()
{
  // The routine should be called after checkpoint is created.
  AMANZI_ASSERT(rhs_checkpoint_ != Teuchos::null);

  // restore accumulation and source terms
  *rhs_ = *rhs_checkpoint_;

  // restore local matrices without boundary conditions
  for (auto& it : *this) {
    it->RestoreCheckPoint();
  }

  assembly_complete_ = false;
  compute_complete_ = false;
}


/* ******************************************************************
* New implementation of check-point algorithm.
****************************************************************** */
int
Operator::CopyShadowToMaster(int iops)
{
  int nops = ops_.size();
  AMANZI_ASSERT(iops < nops);
  ops_[iops]->CopyShadowToMaster();
  assembly_complete_ = false;
  compute_complete_ = false;

  return 0;
}


/* ******************************************************************
* Find a matrix block matching the given pattern.
****************************************************************** */
Operator::const_op_iterator
Operator::FindMatrixOp(int schema_dofs, int matching_rule, bool action) const
{
  for (const_op_iterator it = begin(); it != end(); ++it) {
    if ((*it)->Matches(schema_dofs, matching_rule)) {
      return it;
    }
  }

  if (action) {
    Errors::Message msg;
    msg << "Operators: Matching rule " << matching_rule << " not found.\n";
    Exceptions::amanzi_throw(msg);
  }

  return end();
}


/* ******************************************************************
* Find a matrix block matching the given pattern.
****************************************************************** */
Operator::op_iterator
Operator::FindMatrixOp(int schema_dofs, int matching_rule, bool action)
{
  for (op_iterator it = begin(); it != end(); ++it) {
    if ((*it)->Matches(schema_dofs, matching_rule)) {
      return it;
    }
  }

  if (action) {
    Errors::Message msg;
    msg << "Operators: Matching rule " << matching_rule << " not found.\n";
    Exceptions::amanzi_throw(msg);
  }

  return end();
}


/* ******************************************************************
* Block mutate: these change the operator's structure (the set of Ops
* it owns) and so are only valid prior to the first
* SymbolicAssembleMatrix() call, which fixes the matrix structure.
****************************************************************** */
void
Operator::AssertStructureNotLocked_() const
{
  if (structure_locked_) {
    Errors::Message msg("Operator: cannot change the structure of the operator (add/replace/erase "
                        "Ops) after SymbolicAssembleMatrix() has been called.");
    Exceptions::amanzi_throw(msg);
  }
}

void
Operator::OpPushBack(const Teuchos::RCP<Op>& op)
{
  AssertStructureNotLocked_();
  ops_.push_back(op);
}

void
Operator::OpExtend(op_iterator begin, op_iterator end)
{
  AssertStructureNotLocked_();
  int nops = ops_.size();
  int nnew = nops + std::distance(begin, end);

  ops_.reserve(nnew);
  ops_.insert(ops_.end(), begin, end);
}

void
Operator::OpReplace(const Teuchos::RCP<Op>& op, int index)
{
  AssertStructureNotLocked_();
  ops_[index] = op;
}

void
Operator::OpErase(op_iterator begin, op_iterator end)
{
  AssertStructureNotLocked_();
  ops_.erase(begin, end);
}

void
Operator::OpErase(op_iterator begin)
{
  AssertStructureNotLocked_();
  ops_.erase(begin);
}


/* ******************************************************************
* Generic error message.
****************************************************************** */
int
Operator::SchemaMismatch_(const std::string& schema1, const std::string& schema2) const
{
  std::stringstream err;
  err << "Schemas mismatch: " << schema1 << " != " << schema2;
  Errors::Message message(err.str());
  Exceptions::amanzi_throw(message);
  return 1;
}


/* ******************************************************************
* Populates matrix entries.
****************************************************************** */
std::string
Operator::PrintDiagnostics() const
{
  std::stringstream msg;
  for (const_op_iterator it = begin(); it != end(); ++it) {
    msg << "<" << (*it)->schema_string << "> ";
  }
  return msg.str();
}


/* ******************************************************************
* Visit methods for Apply: Cell.
****************************************************************** */
int
Operator::ApplyMatrixFreeOp(const Op_Cell_FaceCell& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


int
Operator::ApplyMatrixFreeOp(const Op_Cell_Face& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


int
Operator::ApplyMatrixFreeOp(const Op_Cell_Node& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


int
Operator::ApplyMatrixFreeOp(const Op_Cell_Edge& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


int
Operator::ApplyMatrixFreeOp(const Op_Cell_Cell& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


int
Operator::ApplyMatrixFreeOp(const Op_Cell_Schema& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for Apply: Face
****************************************************************** */
int
Operator::ApplyMatrixFreeOp(const Op_Face_Cell& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}

int
Operator::ApplyMatrixFreeOp(const Op_Face_CellBndFace& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


int
Operator::ApplyMatrixFreeOp(const Op_Face_Schema& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


int
Operator::ApplyMatrixFreeOp(const Op_Face_Face& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for Apply: Edges
****************************************************************** */
int
Operator::ApplyMatrixFreeOp(const Op_Edge_Edge& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for Apply: Node
****************************************************************** */
int
Operator::ApplyMatrixFreeOp(const Op_Node_Node& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


int
Operator::ApplyMatrixFreeOp(const Op_Node_Schema& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for Apply: SurfaceCell
****************************************************************** */
int
Operator::ApplyMatrixFreeOp(const Op_SurfaceCell_SurfaceCell& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for Apply: SurfaceFace
****************************************************************** */
int
Operator::ApplyMatrixFreeOp(const Op_SurfaceFace_SurfaceCell& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}

/* ******************************************************************
* Visit methods for Apply: Mesh Injection
****************************************************************** */
int
Operator::ApplyMatrixFreeOp(const Op_MeshInjection& op,
                            const CompositeVector& X,
                            CompositeVector& Y) const
{
  return SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for symbolic assemble: Cell.
****************************************************************** */
void
Operator::SymbolicAssembleMatrixOp(const Op_Cell_FaceCell& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::SymbolicAssembleMatrixOp(const Op_Cell_Face& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::SymbolicAssembleMatrixOp(const Op_Cell_Node& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::SymbolicAssembleMatrixOp(const Op_Cell_Edge& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::SymbolicAssembleMatrixOp(const Op_Cell_Cell& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::SymbolicAssembleMatrixOp(const Op_Cell_Schema& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for symbolic assemble: Face.
****************************************************************** */
void
Operator::SymbolicAssembleMatrixOp(const Op_Face_Cell& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}

void
Operator::SymbolicAssembleMatrixOp(const Op_Face_CellBndFace& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::SymbolicAssembleMatrixOp(const Op_Face_Schema& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::SymbolicAssembleMatrixOp(const Op_Face_Face& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for symbolic assemble: Edge.
****************************************************************** */
void
Operator::SymbolicAssembleMatrixOp(const Op_Edge_Edge& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for symbolic assemble: Node.
****************************************************************** */
void
Operator::SymbolicAssembleMatrixOp(const Op_Node_Node& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::SymbolicAssembleMatrixOp(const Op_Node_Schema& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for symbolic assemble: SurfaceCell
****************************************************************** */
void
Operator::SymbolicAssembleMatrixOp(const Op_SurfaceCell_SurfaceCell& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for symbolic assemble: SurfaceFace.
****************************************************************** */
void
Operator::SymbolicAssembleMatrixOp(const Op_SurfaceFace_SurfaceCell& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}

/* ******************************************************************
* Visit methods for symbolic assemble: mesh injection
****************************************************************** */
void
Operator::SymbolicAssembleMatrixOp(const Op_MeshInjection& op,
                                   const SuperMap& map,
                                   GraphFE& graph,
                                   int my_block_row,
                                   int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for assemble: Cell.
****************************************************************** */
void
Operator::AssembleMatrixOp(const Op_Cell_FaceCell& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::AssembleMatrixOp(const Op_Cell_Face& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::AssembleMatrixOp(const Op_Cell_Node& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::AssembleMatrixOp(const Op_Cell_Edge& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::AssembleMatrixOp(const Op_Cell_Cell& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::AssembleMatrixOp(const Op_Cell_Schema& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for assemble: Face.
****************************************************************** */
void
Operator::AssembleMatrixOp(const Op_Face_Cell& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}

void
Operator::AssembleMatrixOp(const Op_Face_CellBndFace& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::AssembleMatrixOp(const Op_Face_Schema& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


void
Operator::AssembleMatrixOp(const Op_Face_Face& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for assemble: Edge.
****************************************************************** */
void
Operator::AssembleMatrixOp(const Op_Edge_Edge& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for assemble: Node.
****************************************************************** */
void
Operator::AssembleMatrixOp(const Op_Node_Node& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}

void
Operator::AssembleMatrixOp(const Op_Node_Schema& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  SchemaMismatch_(op.schema_string, schema_string_);
}


/* ******************************************************************
* Visit methods for assemble: Surface Cell
****************************************************************** */
void
Operator::AssembleMatrixOp(const Op_SurfaceCell_SurfaceCell& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  std::stringstream err;
  err << "Assemble matrix: invalid schema combination -- " << op.schema_string
      << " cannot be used with a matrix on " << schema_string_;
  Errors::Message message(err.str());
  Exceptions::amanzi_throw(message);
}


/* ******************************************************************
* Visit methods for assemble: Surface Face
****************************************************************** */
void
Operator::AssembleMatrixOp(const Op_SurfaceFace_SurfaceCell& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  std::stringstream err;
  err << "Assemble matrix: invalid schema combination -- " << op.schema_string
      << " cannot be used with a matrix on " << schema_string_;
  Errors::Message message(err.str());
  Exceptions::amanzi_throw(message);
}


/* ******************************************************************
* Visit methods for assemble: mesh injection
****************************************************************** */
void
Operator::AssembleMatrixOp(const Op_MeshInjection& op,
                           const SuperMap& map,
                           MatrixFE& mat,
                           int my_block_row,
                           int my_block_col) const
{
  std::stringstream err;
  err << "Assemble matrix: invalid schema combination -- " << op.schema_string
      << " cannot be used with a matrix on " << schema_string_;
  Errors::Message message(err.str());
  Exceptions::amanzi_throw(message);
}


/* ******************************************************************
* Copy constructor.
****************************************************************** */
Teuchos::RCP<Operator>
Operator::Clone() const
{
  Errors::Message msg("Cloning of a derived Operator class is missing");
  Exceptions::amanzi_throw(msg);
  return Teuchos::null;
}


/* ******************************************************************
* Clean up matrices, preconditioner, deep-clone right-hand side.
****************************************************************** */
void Operator::afterClone()
{
  if (rhs_.get()) 
    rhs_ = Teuchos::rcp(new CompositeVector(*rhs_));
  if (rhs_checkpoint_.get())
    rhs_checkpoint_ = Teuchos::rcp(new CompositeVector(*rhs_checkpoint_));

  initialize_complete_ = false;
  compute_complete_ = false;
  assembly_complete_ = false;

  A_ = Teuchos::null;
  preconditioner_ = Teuchos::null;
  Amat_ = Teuchos::null;
  // smap_ = Teuchos::null;
}


/* ******************************************************************
* Rudimentary quality control
****************************************************************** */
void
Operator::Verify() const
{
  for (const auto& it : *this) it->Verify();
}

} // namespace Operators
} // namespace Amanzi
