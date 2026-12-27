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

  Operator whose unknowns are CELL + FACE, but which assembles the
  FACE only system and Schur complements cells.

  This uses special assembly.  Apply is done as if we had the full FACE+CELL
  system.  SymbolicAssembly() is done as if we had the CELL system, but with an
  additional step to get the layout due to the Schur'd system on FACE+CELL.
  Assemble, however, is done using a totally different approach.
*/

#include <vector>
#include "EpetraExt_RowMatrixOut.h"

#include "SuperMap.hh"
#include "GraphFE.hh"
#include "MatrixFE.hh"
#include "InverseFactory.hh"

#include "OperatorDefs.hh"
#include "OperatorUtils.hh"
#include "Op.hh"
#include "Op_Cell_FaceCell.hh"
#include "Op_Cell_Face.hh"
#include "Operator_FaceCellSff.hh"


namespace Amanzi {
namespace Operators {


/* ******************************************************************
* Special assemble algorithm is required to deal with Schur complement.
****************************************************************** */
void
Operator_FaceCellSff::AssembleMatrix(const SuperMap& map,
                                     MatrixFE& matrix,
                                     int my_block_row,
                                     int my_block_col) const
{
  // Check preconditions -- Scc must have exactly one CELL+FACE schema,
  // and no other CELL schemas that are not simply diagonal CELL_CELL.
  // Additionally, collect the diagonal for inversion.
  Epetra_MultiVector D_c(mesh_->getMap(AmanziMesh::Entity_kind::CELL, false), 1);

  for (const_op_iterator it = begin(); it != end(); ++it) {
    if ((*it)->schema_old() & OPERATOR_SCHEMA_DOFS_CELL) {
      if (((*it)->schema_old() == (OPERATOR_SCHEMA_BASE_CELL | OPERATOR_SCHEMA_DOFS_CELL)) &&
          ((*it)->diag->MyLength() == ncells_owned)) {
        // diagonal schema
        for (int c = 0; c != ncells_owned; ++c) {
          D_c[0][c] += (*(*it)->diag)[0][c];
        }
      }
    }
  }

  // schur complement
  int i_schur = 0;
  for (const_op_iterator it = begin(); it != end(); ++it) {
    if ((*it)->schema_old() ==
        (OPERATOR_SCHEMA_BASE_CELL | OPERATOR_SCHEMA_DOFS_CELL | OPERATOR_SCHEMA_DOFS_FACE)) {
      AMANZI_ASSERT((*it)->matrices.size() == ncells_owned);

      // create or get extra ops, and keep them for future use
      Teuchos::RCP<Op_Cell_Face> schur_op;

      if (schur_ops_.size() > i_schur) {
        // get existing
        schur_op = schur_ops_[i_schur];
      } else {
        // create and fill
        AMANZI_ASSERT(i_schur == schur_ops_.size());
        std::string name = "Sff alt CELL_FACE";
        schur_op = Teuchos::rcp(new Op_Cell_Face(name, mesh_));
        schur_ops_.push_back(schur_op);
        for (int c = 0; c != ncells_owned; ++c) {
          int nfaces = mesh_->getCellNumFaces(c);
          schur_op->matrices[c] = WhetStone::DenseMatrix(nfaces, nfaces);
        }
      }

      // populate the schur component
      for (int c = 0; c != ncells_owned; ++c) {
        const auto& faces = mesh_->getCellFaces(c);
        int nfaces = faces.size();

        WhetStone::DenseMatrix& Scell = schur_op->matrices[c];
        WhetStone::DenseMatrix& Acell = (*it)->matrices[c];

        double tmp = Acell(nfaces, nfaces) + D_c[0][c];

        for (int n = 0; n < nfaces; n++) {
          for (int m = 0; m < nfaces; m++) {
            Scell(n, m) = Acell(n, m) - Acell(n, nfaces) * Acell(nfaces, m) / tmp;
          }
        }
      }

      // Assemble this Schur Op into matrix
      schur_op->AssembleMatrixOp(this, map, matrix, my_block_row, my_block_col);
    } else if (((*it)->schema_old() == (OPERATOR_SCHEMA_BASE_CELL | OPERATOR_SCHEMA_DOFS_CELL)) &&
               ((*it)->diag->MyLength() == ncells_owned)) {
      // pass, already part of cell inverse
    } else {
      (*it)->AssembleMatrixOp(this, map, matrix, my_block_row, my_block_col);
    }
  }
}


/* ******************************************************************
* Visit method for Apply -- this is identical to Operator_FaceCell's
* version.
****************************************************************** */
int
Operator_FaceCellSff::ApplyMatrixFreeOp(const Op_Cell_FaceCell& op,
                                        const CompositeVector& X,
                                        CompositeVector& Y) const
{
  AMANZI_ASSERT(op.matrices.size() == ncells_owned);
  const Epetra_MultiVector& Xf = *X.ViewComponent("face", true);
  const Epetra_MultiVector& Xc = *X.ViewComponent("cell");
  {
    Epetra_MultiVector& Yf = *Y.ViewComponent("face", true);
    Epetra_MultiVector& Yc = *Y.ViewComponent("cell");

    for (int c = 0; c != ncells_owned; ++c) {
      const auto& faces = mesh_->getCellFaces(c);
      int nfaces = faces.size();

      WhetStone::DenseVector v(nfaces + 1), av(nfaces + 1);
      for (int n = 0; n != nfaces; ++n) {
        v(n) = Xf[0][faces[n]];
      }
      v(nfaces) = Xc[0][c];

      const WhetStone::DenseMatrix& Acell = op.matrices[c];
      Acell.Multiply(v, av, false);

      for (int n = 0; n != nfaces; ++n) {
        Yf[0][faces[n]] += av(n);
      }
      Yc[0][c] += av(nfaces);
    }
  }
  return 0;
}


/* ******************************************************************
* Create a global matrix.
****************************************************************** */
void
Operator_FaceCellSff::SymbolicAssembleMatrix()
{
  // SuperMap for Sff is face only
  CompositeVectorSpace smap_space;
  smap_space.SetMesh(mesh_)->SetComponent("face", AmanziMesh::Entity_kind::FACE, 1);
  smap_ = createSuperMap(smap_space);

  // create the graph
  int row_size = MaxRowSize(*mesh_, schema(), 1);
  Teuchos::RCP<GraphFE> graph =
    Teuchos::rcp(new GraphFE(smap_->Map(), smap_->GhostedMap(), smap_->GhostedMap(), row_size));

  Operator::SymbolicAssembleMatrix(*smap_, *graph, 0, 0);

  // Completing and optimizing the graphs
  int ierr = graph->FillComplete(smap_->Map(), smap_->Map());
  AMANZI_ASSERT(!ierr);

  // create global matrix
  Amat_ = Teuchos::rcp(new MatrixFE(graph));
  A_ = Amat_->Matrix();
  lockStructure();

  assembly_complete_ = false;
  compute_complete_ = false;
}


/* ******************************************************************
* visit method for sparsity structure of Schur complement
****************************************************************** */
void
Operator_FaceCellSff::SymbolicAssembleMatrixOp(const Op_Cell_FaceCell& op,
                                               const SuperMap& map,
                                               GraphFE& graph,
                                               int my_block_row,
                                               int my_block_col) const
{
  std::string name = "Sff alt CELL_FACE";
  Op_Cell_Face schur_op(name, mesh_);
  Operator_FaceCell::SymbolicAssembleMatrixOp(schur_op, map, graph, my_block_row, my_block_col);
}

void
Operator_FaceCellSff::InitializeInverse()
{
  if (!inverse_pars_set_) {
    Errors::Message msg("No inverse parameter list.  Provide a sublist \"inverse\" or ensure "
                        "set_inverse_parameters() is called.");
    msg << " In: " << typeid(*this).name() << "\n";
    Exceptions::amanzi_throw(msg);
  }

  schur_inv_ = Teuchos::rcp(new AmanziSolvers::InverseSchurComplement());
  schur_inv_->set_inverse_parameters(inv_plist_);
  schur_inv_->set_matrix(Teuchos::rcpFromRef(*this));

  if (inv_plist_.isParameter("iterative method")) {
    preconditioner_ =
      AmanziSolvers::createIterativeMethod(inv_plist_, Teuchos::rcpFromRef(*this), schur_inv_);
  } else {
    preconditioner_ = schur_inv_;
  }
  preconditioner_->InitializeInverse();
  initialize_complete_ = true;
  compute_complete_ = false;
}

/* ******************************************************************
* Copy constructor.
****************************************************************** */
Teuchos::RCP<Operator>
Operator_FaceCellSff::Clone() const
{
  auto tmp = Teuchos::rcp(new Operator_FaceCellSff(*this));
  tmp->afterClone();
  return tmp;
}

} // namespace Operators
} // namespace Amanzi
