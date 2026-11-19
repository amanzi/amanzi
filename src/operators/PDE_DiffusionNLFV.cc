/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Daniil Svyatskiy (dasvyat@lanl.gov)
           Konstantin Lipnikov (lipnikov@lanl.gov)
*/

/*
  Operators

*/

#include <vector>

// Amanzi
#include "MeshAlgorithms.hh"
#include "nlfv.hh"
#include "ParallelCommunication.hh"

#include "Op_Face_Cell.hh"
#include "OperatorDefs.hh"
#include "Operator_Cell.hh"
#include "PDE_DiffusionNLFV.hh"

namespace Amanzi {
namespace Operators {

/* ******************************************************************
* Initialization
****************************************************************** */
void
PDE_DiffusionNLFV::Init_(Teuchos::ParameterList& plist)
{
  // Define stencil for the FV diffusion method.
  local_op_schema_ = OPERATOR_SCHEMA_BASE_FACE | OPERATOR_SCHEMA_DOFS_CELL;

  // create or check the existing Operator
  if (global_op_ == Teuchos::null) {
    // constructor was given a mesh
    global_op_schema_ = OPERATOR_SCHEMA_DOFS_CELL;

    // build the CVS from the global schema
    Teuchos::RCP<CompositeVectorSpace> cvs = Teuchos::rcp(new CompositeVectorSpace());
    cvs->SetMesh(mesh_)->SetGhosted(true);
    cvs->AddComponent("cell", AmanziMesh::Entity_kind::CELL, 1);

    global_op_ = Teuchos::rcp(new Operator_Cell(cvs, plist, global_op_schema_));

  } else {
    // constructor was given an Operator
    global_op_schema_ = global_op_->schema();
    mesh_ = global_op_->DomainMap().Mesh();
  }

  // create the local Op and register it with the global Operator
  std::string name = "Diffusion: FACE_CELL";
  local_op_ = Teuchos::rcp(new Op_Face_Cell(name, mesh_));
  global_op_->OpPushBack(local_op_);

  // upwind options (not used yet)
  std::string uwname = plist.get<std::string>("nonlinear coefficient", "upwind: face");
  little_k_ = OPERATOR_LITTLE_K_UPWIND;
  if (uwname == "none") {
    little_k_ = OPERATOR_LITTLE_K_NONE;
    // } else {
    //   msg << "PDE_DiffusionNLFV: unknown or not supported upwind scheme specified.";
    //   Exceptions::amanzi_throw(msg);
  }

  // DEPRECATED INPUT -- remove this error eventually --etc
  if (plist.isParameter("newton correction")) {
    Errors::Message msg;
    msg << "PDE_DiffusionNLFV: DEPRECATED: \"newton correction\" has been removed in favor of "
           "\"Newton correction\"";
    Exceptions::amanzi_throw(msg);
  }

  // Newton correction terms
  std::string jacobian = plist.get<std::string>("Newton correction", "none");
  if (jacobian == "none") {
    newton_correction_ = OPERATOR_DIFFUSION_JACOBIAN_NONE;
  } else if (jacobian == "approximate Jacobian") {
    newton_correction_ = OPERATOR_DIFFUSION_JACOBIAN_APPROXIMATE;

    name = "Diffusion: FACE_CELL Jacobian terms";
    jac_op_ = Teuchos::rcp(new Op_Face_Cell(name, mesh_));

    global_op_->OpPushBack(jac_op_);
  } else if (jacobian == "true Jacobian") {
    newton_correction_ = OPERATOR_DIFFUSION_JACOBIAN_TRUE;
    Errors::Message msg("PDE_DiffusionNLFV: \"true Jacobian\" not supported -- maybe you mean "
                        "\"approximate Jacobian\"?");
    Exceptions::amanzi_throw(msg);
  } else {
    Errors::Message msg;
    msg << "PDE_DiffusionNLFV: invalid parameter \"" << jacobian
        << "\" for option \"Newton correction\" -- valid are: \"none\", \"approximate Jacobian\"";
    Exceptions::amanzi_throw(msg);
  }

  // other data
  dim_ = mesh_->getSpaceDimension();
  manifold_dim_ = mesh_->getManifoldDimension();
}


/* ******************************************************************
* Setup methods: krel and dkdp must be called after calling a
* setup with K absolute
****************************************************************** */
void
PDE_DiffusionNLFV::SetScalarCoefficient(const Teuchos::RCP<const CompositeVector>& k,
                                        const Teuchos::RCP<const CompositeVector>& dkdp)
{
  stencil_initialized_ = false;

  k_ = k;
  dkdp_ = dkdp;

  if (k_ != Teuchos::null) {
    if (little_k_ == OPERATOR_LITTLE_K_UPWIND) {
      AMANZI_ASSERT(k_->HasComponent("face"));
    }
  }
  //  if (dkdp_ != Teuchos::null) AMANZI_ASSERT(dkdp_->HasComponent("cell"));
}


/* ******************************************************************
* Compute harmonic averaging points (function of geometry and tensor)
* and the positive decomposition of face conormals. The face-based
* data from left and right cells are ordered by the global cells ids.
****************************************************************** */
void
PDE_DiffusionNLFV::InitStencils_()
{
  const std::vector<int>& bc_model = bcs_trial_[0]->bc_model();

  // allocate persistent memory
  CompositeVectorSpace cvs;
  cvs.SetMesh(mesh_)
    ->SetGhosted(true)
    ->AddComponent("hap", AmanziMesh::Entity_kind::FACE, dim_)
    ->AddComponent("gamma", AmanziMesh::Entity_kind::FACE, 1)
    ->AddComponent("weight", AmanziMesh::Entity_kind::FACE, 2 * dim_)
    ->AddComponent("flux_data", AmanziMesh::Entity_kind::FACE, 2 * dim_);
  stencil_data_ = Teuchos::rcp(new CompositeVector(cvs));

  Epetra_MultiVector& hap = *stencil_data_->ViewComponent("hap", true);
  Epetra_MultiVector& gamma = *stencil_data_->ViewComponent("gamma", true);
  Epetra_MultiVector& weight = *stencil_data_->ViewComponent("weight", true);

  stencil_data_->PutScalarMasterAndGhosted(0.0);

  stencil_faces_.resize(2 * dim_);
  stencil_cells_.resize(2 * dim_);
  for (int i = 0; i < 2 * dim_; ++i) {
    stencil_faces_[i] =
      Teuchos::rcp(new Epetra_IntVector(mesh_->getMap(AmanziMesh::Entity_kind::FACE, true)));
    stencil_cells_[i] =
      Teuchos::rcp(new Epetra_IntVector(mesh_->getMap(AmanziMesh::Entity_kind::FACE, true)));

    stencil_faces_[i]->PutValue(0);
    stencil_cells_[i]->PutValue(0);
  }

  // allocate temporary memory for distributed tensor
  CompositeVectorSpace cvs_tmp;
  cvs_tmp.SetMesh(mesh_)->SetGhosted(true)->AddComponent(
    "tensor", AmanziMesh::Entity_kind::CELL, dim_ * dim_);
  Teuchos::RCP<CompositeVector> cv_tmp = Teuchos::rcp(new CompositeVector(cvs_tmp));
  Epetra_MultiVector& Ktmp = *cv_tmp->ViewComponent("tensor", true);

  // instantiate variables to access supporting tools
  WhetStone::NLFV nlfv(mesh_);

  // distribute diffusion tensor FIXME
  WhetStone::Tensor Kdefault(dim_, 1);
  Kdefault(0, 0) = 1.0;

  WhetStone::DenseVector data(dim_ * dim_);
  for (int c = 0; c < ncells_owned; ++c) {
    const auto& Kc = K_.get() ? (*K_)[c] : Kdefault;
    WhetStone::TensorToVector(Kc, data);
    for (int i = 0; i < dim_ * dim_; ++i) {
      Ktmp[i][c] = data(i);
    }
  }
  cv_tmp->ScatterMasterToGhosted();

  // calculate harmonic averaging points (HAPs)
  int c1, c2;
  double hap_weight;
  WhetStone::Tensor T(dim_, 2);
  AmanziGeometry::Point Kn1(dim_), Kn2(dim_), p(dim_);

  for (int f = 0; f < nfaces_owned; f++) {
    auto cells = mesh_->getFaceCells(f);
    int ncells = cells.size();

    if (ncells == 2) {
      const AmanziGeometry::Point& normal = mesh_->getFaceNormal(f);
      OrderCellsByGlobalId_(cells, c1, c2);

      // create to conormals
      for (int i = 0; i < dim_ * dim_; ++i) data(i) = Ktmp[i][c1];
      VectorToTensor(data, T);
      Kn1 = T * normal;

      for (int i = 0; i < dim_ * dim_; ++i) data(i) = Ktmp[i][c2];
      VectorToTensor(data, T);
      Kn2 = T * normal;

      nlfv.HarmonicAveragingPoint(f, c1, c2, Kn1, Kn2, p, hap_weight);
    } else {
      p = mesh_->getFaceCentroid(f);
      hap_weight = 0.0;
    }

    // factor going to stencil should be (1 - weight)
    for (int i = 0; i < dim_; ++i) hap[i][f] = p[i];
    gamma[0][f] = 1.0 - hap_weight;
  }

  stencil_data_->ScatterMasterToGhosted("hap");
  stencil_data_->ScatterMasterToGhosted("gamma");

  // calculate coefficients in positive decompositions of conormals
  int dir;
  AmanziGeometry::Point conormal(dim_), v(dim_);
  std::vector<AmanziGeometry::Point> tau;

  for (int c = 0; c < ncells_owned; c++) {
    const AmanziGeometry::Point& xc = mesh_->getCellCentroid(c);
    const auto& Kc = K_.get() ? (*K_)[c] : Kdefault;

    // calculate list of candidate vectors
    const auto& [faces, dirs] = mesh_->getCellFacesAndDirections(c);
    int nfaces = faces.size();

    tau.clear();
    for (int n = 0; n < nfaces; n++) {
      int f = faces[n];
      if (bc_model[f] == OPERATOR_BC_NEUMANN) {
        const AmanziGeometry::Point& normal = mesh_->getFaceNormal(f, c, &dir);
        v = Kc * normal;
      } else {
        for (int i = 0; i < dim_; ++i) v[i] = hap[i][f] - xc[i];
      }
      tau.push_back(v);
    }

    // decompose co-normals
    int ierr, ids[3];
    double ws[3];
    for (int n = 0; n < nfaces; n++) {
      int f = faces[n];
      const AmanziGeometry::Point& normal = mesh_->getFaceNormal(f, c, &dir);
      conormal = Kc * normal;

      ierr = nlfv.PositiveDecomposition(n, tau, conormal, manifold_dim_, ws, ids);
      AMANZI_ASSERT(ierr == 0);

      auto cells = mesh_->getFaceCells(f);
      OrderCellsByGlobalId_(cells, c1, c2);
      int k = (c == c1) ? 0 : dim_;

      for (int i = 0; i < dim_; i++) {
        weight[k + i][f] = ws[i];
        (*stencil_faces_[k + i])[f] = faces[ids[i]];
        (*stencil_cells_[k + i])[f] = AmanziMesh::getFaceAdjacentCell(*mesh_, c, faces[ids[i]]);
      }
    }
  }  
  
  // distribute stencils
  stencil_data_->GatherGhostedToMaster("weight");
  stencil_data_->ScatterMasterToGhosted("weight");

  ParallelCommunication pp(mesh_);
  for (int i = 0; i < 2 * dim_; ++i) {
    pp.CombineGhostEntity2MasterEntity(
      AmanziMesh::Entity_kind::FACE, *stencil_faces_[i], (Epetra_CombineMode)Add);
    pp.CombineGhostEntity2MasterEntity(
      AmanziMesh::Entity_kind::FACE, *stencil_cells_[i], (Epetra_CombineMode)Add);

    pp.CopyMasterEntity2GhostEntity(AmanziMesh::Entity_kind::FACE, *stencil_faces_[i]);
    pp.CopyMasterEntity2GhostEntity(AmanziMesh::Entity_kind::FACE, *stencil_cells_[i]);
  }


  //std::cout<<"stencil 9: ";
  //for (int n=0; n<6; n++) std::cout<<(*stencil_faces_[n])[9]<<" ";
  //std::cout<<"\n";

  
  stencil_initialized_ = true;
}


/* ******************************************************************
* Populate face-based 2x2 matrices on interior faces and 1x1 matrices
* on boundary faces. We avoid round-off operations since the stencils
* already incorporate them.
****************************************************************** */
void
PDE_DiffusionNLFV::UpdateMatrices(const Teuchos::Ptr<const CompositeVector>& flux,
                                  const Teuchos::Ptr<const CompositeVector>& u)
{
  if (!stencil_initialized_) InitStencils_();
  if (k_ != Teuchos::null) k_->ScatterMasterToGhosted("face");

  Epetra_MultiVector& hap_gamma = *stencil_data_->ViewComponent("gamma", true);
  Epetra_MultiVector& weight = *stencil_data_->ViewComponent("weight", true);
  Epetra_MultiVector& flux_data = *stencil_data_->ViewComponent("flux_data", true);

  // allocate auxiliary matrix structure
  CompositeVectorSpace cvs;
  cvs.SetMesh(mesh_)->SetGhosted(true)->AddComponent("face", AmanziMesh::Entity_kind::FACE, 2);
  CompositeVector matrix_cv(cvs), sideflux_cv(cvs);

  Epetra_MultiVector& matrix = *matrix_cv.ViewComponent("face", true);
  Epetra_MultiVector& sideflux = *sideflux_cv.ViewComponent("face", true);

  // calculate one-sides flux corrections. Since a flux stencil can
  // occupy (dim_ + 1) cells, we need parallel communications.
  OneSidedFluxCorrections_(1, *u, sideflux_cv);
  //std::cout<<"sideflux\n"<<sideflux<<"\n";
  
  // un-rolling little-k data
  Teuchos::RCP<const Epetra_MultiVector> k_face = Teuchos::null;
  if (k_ != Teuchos::null) k_face = k_->ViewComponent("face");


  
  // split each stencil between different local matrices
  int c1, c2, c3, c4, k1, k2;

  matrix_cv.PutScalarMasterAndGhosted(0.0);
  flux_data.PutScalar(0.0);

  for (int c = 0; c < ncells_owned; ++c) {
    const auto& faces = mesh_->getCellFaces(c);
    int nfaces = faces.size();

    for (int n = 0; n < nfaces; ++n) {
      int f = faces[n];
      auto cells = mesh_->getFaceCells(f);
      int ncells = cells.size();

      OrderCellsByGlobalId_(cells, c1, c2);
      k1 = (c1 == c) ? 0 : 1;
      k2 = k1 * dim_;

      // calculate little_k on the current face
      double kf(1.0);
      if (k_face.get() ) kf = (*k_face)[0][f];

      // Calculate solution-dependent weigths using corrections to the
      // two-point flux. Note mu does not depend on one-sided flux.
      double gamma, g1, g2, gg(-1.0), w1, w2(0.0), tpfa, mu(1.0);

      gamma = hap_gamma[0][f];
      if (ncells == 2) {
        w1 = weight[0][f] * gamma;
        w2 = weight[dim_][f] * (1.0 - gamma);

        g1 = sideflux[0][f];
        g2 = sideflux[1][f];
        gg = g1 * g2;


        g1 = fabs(g1);
        g2 = fabs(g2);
        mu = (g1 + g2 == 0.0) ? 0.5 : g2 / (g1 + g2);
        
      } else {
        w1 = weight[0][f];
      }
      
      tpfa = mu * w1 + (1.0 - mu) * w2;

      //if (f==9) std::cout<<"matrix f9 "<<"c"<<c<<" mu "<<mu<<" w1 "<<w1<<" w2 "<<w2<<" kf "<<kf<<"\n";

      //if (f==9) std::cout<<"matrix f9 "<<"c"<<c<<" "<<matrix[0][9]<<" "<<matrix[1][9]<<"\n";
      matrix[k1][f] += kf * tpfa;
      flux_data[k2][f] = kf * tpfa;

      //if (f==9) std::cout<<"matrix f9 "<<"c"<<c<<" "<<matrix[0][9]<<" "<<matrix[1][9]<<"\n";

      // remaining terms of one-sided flux in cell c. Now we need
      // to select mu depending on the one-sided flux.
      if (gg < 0.0) {
        if (c1 != c) mu = 1.0 - mu;
        for (int i = 1; i < dim_; i++) {
          int f1 = (*stencil_faces_[i + k2])[f];
          auto cells_tmp = mesh_->getFaceCells(f1);
          
          gamma = hap_gamma[0][f1];
          OrderCellsByGlobalId_(cells_tmp, c3, c4);

          //if (f1==9) std::cout<<"Aux matrix c="<<c<<" f="<<f<<" stencil "<<(*stencil_faces_[1 + k2])[f]<<" "<<(*stencil_faces_[2 + k2])[f] <<"\n";
          
          k1 = 0;
          if (c3 != c) {
            gamma = 1.0 - gamma;
            k1 = 1;
          }

          double tmp = ncells * weight[i + k2][f] * gamma * mu;
          matrix[k1][f1] += kf * tmp;
          flux_data[k2 + i][f] = kf * tmp;
        }
      }
    }
  }


  //std::cout<<"matrix 9 " <<matrix[0][9]<<" "<<matrix[1][9]<<"\n";
  //exit(0);
  
  //stencil_data_->ScatterMasterToGhosted("flux_data");

  stencil_data_->GatherGhostedToMaster("flux_data");
  matrix_cv.GatherGhostedToMaster();

  // populate local matrices
  for (int f = 0; f < nfaces_owned; ++f) {
    auto cells = mesh_->getFaceCells(f);
    int ncells = cells.size();

    WhetStone::DenseMatrix Aface(ncells, ncells);

    if (ncells == 2) {
      k1 = OrderCellsByGlobalId_(cells, c3, c4);
      k2 = 1 - k1;
      Aface(0, 0) = matrix[k1][f];
      Aface(0, 1) = -matrix[k1][f];

      Aface(1, 0) = -matrix[k2][f];
      Aface(1, 1) = matrix[k2][f];
    } else {
      Aface(0, 0) = matrix[0][f];
    }

    //    if ((ncells==2)&&(f==1)) std::cout<<"Aface "<<f<<" "<<ncells<<"\n"<<Aface<<"\n";
    
    local_op_->matrices[f] = Aface;
  }

  //exit(0);
}


/* ******************************************************************
* Modify operator by adding an upwind approximation of the Newton
* correction term.
****************************************************************** */
void
PDE_DiffusionNLFV::UpdateMatricesNewtonCorrection(const Teuchos::Ptr<const CompositeVector>& flux,
                                                  const Teuchos::Ptr<const CompositeVector>& u,
                                                  double scalar_factor)
{
  // ignore correction if no flux provided.
  if (flux == Teuchos::null) return;

  // Correction is zero for linear problems
  if (k_ == Teuchos::null || dkdp_ == Teuchos::null) return;

  if (k_->HasComponent("face") ) k_->ScatterMasterToGhosted("face");
  if (dkdp_->HasComponent("face") ) dkdp_->ScatterMasterToGhosted("face");

  // Correction is not required
  if (newton_correction_ == OPERATOR_DIFFUSION_JACOBIAN_NONE) return;

  // only works on upwinded methods
  if (little_k_ == OPERATOR_UPWIND_NONE) return;

  const Epetra_MultiVector& kf = *k_->ViewComponent("face");
  const Epetra_MultiVector& dkdp_f = *dkdp_->ViewComponent("face");
  const Epetra_MultiVector& flux_f = *flux->ViewComponent("face");

  // populate the local matrices
  double v, vmod;

  for (int f = 0; f < nfaces_owned; f++) {
    auto cells = mesh_->getFaceCells(f);
    int ncells = cells.size();
    WhetStone::DenseMatrix Aface(ncells, ncells);
    Aface.PutScalar(0.0);

    // We use the upwind discretization of the generalized flux.
    v = std::abs(kf[0][f]) > 0.0 ? flux_f[0][f] * dkdp_f[0][f] / kf[0][f] : 0.0;
    vmod = std::abs(v);

    // prototype for future limiters
    vmod *= scalar_factor;

    // We use the upwind discretization of the generalized flux.
    int i, dir, c1;
    c1 = cells[0];
    mesh_->getFaceNormal(f, c1, &dir);
    i = (v * dir >= 0.0) ? 0 : 1;

    if (ncells == 2) {
      Aface(i, i) = vmod;
      Aface(1 - i, i) = -vmod;
    } else if (i == 0) {
      Aface(0, 0) = vmod;
    }

    jac_op_->matrices[f] = Aface;
  }
}


/* ******************************************************************
*
****************************************************************** */
void
PDE_DiffusionNLFV::UpdateMatricesNewtonCorrection(const Teuchos::Ptr<const CompositeVector>& flux,
                                                  const Teuchos::Ptr<const CompositeVector>& u,
                                                  const Teuchos::Ptr<const CompositeVector>& factor)
{
  // ignore correction if no flux provided.
  if (flux == Teuchos::null) return;

  // Correction is zero for linear problems
  if (k_ == Teuchos::null || dkdp_ == Teuchos::null) return;

  k_->ScatterMasterToGhosted("face");
  dkdp_->ScatterMasterToGhosted("face");

  // Correction is not required
  if (newton_correction_ == OPERATOR_DIFFUSION_JACOBIAN_NONE) return;

  // only works on upwinded methods
  if (little_k_ == OPERATOR_UPWIND_NONE) return;

  const Epetra_MultiVector& kf = *k_->ViewComponent("face");
  const Epetra_MultiVector& dkdp_f = *dkdp_->ViewComponent("face");
  const Epetra_MultiVector& flux_f = *flux->ViewComponent("face");
  const Epetra_MultiVector& factor_cell = *factor->ViewComponent("cell");

  // populate the local matrices
  double v, vmod;

  for (int f = 0; f < nfaces_owned; f++) {
    auto cells = mesh_->getFaceCells(f);
    int ncells = cells.size();
    WhetStone::DenseMatrix Aface(ncells, ncells);
    Aface.PutScalar(0.0);

    // We use the upwind discretization of the generalized flux.
    v = std::abs(kf[0][f]) > 0.0 ? flux_f[0][f] * dkdp_f[0][f] / kf[0][f] : 0.0;
    vmod = std::abs(v);

    double scalar_factor = 0.;
    for (int j = 0; j < ncells; j++) scalar_factor += factor_cell[0][cells[j]];
    scalar_factor *= 1. / ncells;

    // prototype for future limiters
    vmod *= scalar_factor;

    // We use the upwind discretization of the generalized flux.
    int i, dir, c1;
    c1 = cells[0];
    mesh_->getFaceNormal(f, c1, &dir);
    i = (v * dir >= 0.0) ? 0 : 1;

    if (ncells == 2) {
      Aface(i, i) = vmod;
      Aface(1 - i, i) = -vmod;
    } else if (i == 0) {
      Aface(0, 0) = vmod;
    }

    jac_op_->matrices[f] = Aface;
  }
}


/* ******************************************************************
* Calculate one-sided fluxes (i0=0) or flux corrections (i0=1).
****************************************************************** */
void
PDE_DiffusionNLFV::OneSidedFluxCorrections_(int i0,
                                            const CompositeVector& u,
                                            CompositeVector& flux_cv)
{
  // un-rolling composite vectors
  const Epetra_MultiVector& uc = *u.ViewComponent("cell", true);
  Epetra_MultiVector& flux = *flux_cv.ViewComponent("face", true);

  //std::cout<<uc<<"\n";
  
  Epetra_MultiVector& hap_gamma = *stencil_data_->ViewComponent("gamma", true);
  Epetra_MultiVector& weight = *stencil_data_->ViewComponent("weight", true);

  const std::vector<double>& bc_value = bcs_trial_[0]->bc_value();
  const std::vector<int>& bc_model = bcs_trial_[0]->bc_model();

  // un-rolling little-k data
  Teuchos::RCP<const Epetra_MultiVector> k_face = Teuchos::null;
  if (k_ != Teuchos::null) k_face = k_->ViewComponent("face");

  int c1, c2, c3, k1, k2;
  double gamma, tmp;

  flux_cv.PutScalarMasterAndGhosted(0.0);
  for (int c = 0; c < ncells_owned; ++c) {
    const auto& faces = mesh_->getCellFaces(c);
    int nfaces = faces.size();

    for (int n = 0; n < nfaces; ++n) {
      int f = faces[n];
      auto cells = mesh_->getFaceCells(f);

      OrderCellsByGlobalId_(cells, c1, c2);
      k1 = (c1 == c) ? 0 : 1;
      k2 = k1 * dim_;

      // scalar (nonlinear) coefficient
      double kf(1.0);
      if (k_face.get() ) kf = (*k_face)[0][f];

      double sideflux(0.0), neumann_flux(0.0);
      for (int i = i0; i < dim_; ++i) {
        int f1 = (*stencil_faces_[i + k2])[f];
        c3 = (*stencil_cells_[i + k2])[f];
        if (c3 >= 0) {
          auto cells_tmp = mesh_->getFaceCells(f1);
          OrderCellsByGlobalId_(cells_tmp, c1, c2);

          gamma = hap_gamma[0][f1];
          if (c1 != c) gamma = 1.0 - gamma;

          tmp = weight[i + k2][f] * gamma;
          sideflux += tmp * (uc[0][c] - uc[0][c3]);
          //std::cout<<"f "<<f<<"c "<<c<<" c3 "<<c3<<" sideflux "<<sideflux<<"\n";
        } else if (bc_model[f1] == OPERATOR_BC_DIRICHLET) {
          tmp = weight[i + k2][f];
          // mesh_->getFaceNormal(f1, c, &dir);
          sideflux += tmp * (uc[0][c] - MapBoundaryValue_(f1, bc_value[f1])); // * dir;
        } else if (bc_model[f1] == OPERATOR_BC_NEUMANN) {
          tmp = weight[i + k2][f];
          neumann_flux += tmp * bc_value[f1] * mesh_->getFaceArea(f1);
        }
      }

      //if (f==9) std::cout<<"k1 "<<k1<<" sideflux "<<sideflux<<" "<<neumann_flux<<"\n";
      
      flux[k1][f] = kf * sideflux + neumann_flux;
    }
  }

  flux_cv.GatherGhostedToMaster();
  flux_cv.ScatterMasterToGhosted();
}


/* ******************************************************************
* Calculate one-sided fluxes (i0=0) or flux corrections (i0=1).
****************************************************************** */
void
PDE_DiffusionNLFV::OneSidedWeightFluxes_(int i0, const CompositeVector& u, CompositeVector& flux_cv)
{
  // un-rolling composite vectors
  const Epetra_MultiVector& uc = *u.ViewComponent("cell", true);
  Epetra_MultiVector& flux = *flux_cv.ViewComponent("face", true);

  const std::vector<double>& bc_value = bcs_trial_[0]->bc_value();
  const std::vector<int>& bc_model = bcs_trial_[0]->bc_model();
  Epetra_MultiVector& flux_data = *stencil_data_->ViewComponent("flux_data", true);

  int c1, c2, c3, k1, k2;

  flux_cv.PutScalarMasterAndGhosted(0.0);
  for (int c = 0; c < ncells_owned; ++c) {
    const auto& faces = mesh_->getCellFaces(c);
    int nfaces = faces.size();

    for (int n = 0; n < nfaces; ++n) {
      int f = faces[n];
      auto cells = mesh_->getFaceCells(f);

      OrderCellsByGlobalId_(cells, c1, c2);
      k1 = (c1 == c) ? 0 : 1;
      k2 = k1 * dim_;

      double sideflux(0.0), neumann_flux(0.0);
      for (int i = i0; i < dim_; ++i) {
        c3 = (*stencil_cells_[i + k2])[f];
        int f1 = (*stencil_faces_[i + k2])[f];

        if (c3 >= 0) {
          sideflux += flux_data[i + k2][f] * (uc[0][c] - uc[0][c3]);
        } else if (bc_model[f1] == OPERATOR_BC_DIRICHLET) {
          sideflux += flux_data[i + k2][f] * (uc[0][c] - MapBoundaryValue_(f1, bc_value[f1]));
        } else if (bc_model[f1] == OPERATOR_BC_NEUMANN) {
          neumann_flux += flux_data[i + k2][f] * bc_value[f1] * mesh_->getFaceArea(f1);
        }
      }
      flux[k1][f] = sideflux + neumann_flux;
    }
  }

  flux_cv.GatherGhostedToMaster();
  flux_cv.ScatterMasterToGhosted();
}


/* ******************************************************************
* Matrix-based implementation of boundary conditions.
****************************************************************** */
void
PDE_DiffusionNLFV::ApplyBCs(bool primary, bool eliminate, bool essential_eqn)
{
  const std::vector<int>& bc_model = bcs_trial_[0]->bc_model();
  const std::vector<double>& bc_value = bcs_trial_[0]->bc_value();

  Epetra_MultiVector& rhs_cell = *global_op_->rhs()->ViewComponent("cell", true);

  // un-rolling little-k data
  Teuchos::RCP<const Epetra_MultiVector> k_face = Teuchos::null;
  if (k_ != Teuchos::null) k_face = k_->ViewComponent("face");

  for (int f = 0; f < nfaces_owned; f++) {
    if (bc_model[f] != OPERATOR_BC_NONE) {
      auto cells = mesh_->getFaceCells(f);
      int c = cells[0];

      if (bc_model[f] == OPERATOR_BC_DIRICHLET) {
        WhetStone::DenseMatrix& Aface = local_op_->matrices[f];
        rhs_cell[0][c] += Aface(0, 0) * bc_value[f];
      } else if (bc_model[f] == OPERATOR_BC_NEUMANN) {
        WhetStone::DenseMatrix& Aface = local_op_->matrices[f];
        local_op_->matrices_shadow[f] = Aface;

        double kf(1.0);
        if (k_face.get() ) kf = (*k_face)[0][f];

        if (kf != 0.0) rhs_cell[0][c] -= (Aface(0, 0) / kf) * bc_value[f] * mesh_->getFaceArea(f);
        Aface = 0.0;
      }
    }
  }

  return;
}


/* ******************************************************************
* Calculate flux using cell-centered data.
* **************************************************************** */
void
PDE_DiffusionNLFV::UpdateFlux(const Teuchos::Ptr<const CompositeVector>& u,
                              const Teuchos::Ptr<CompositeVector>& flux)
{
  const std::vector<int>& bc_model = bcs_trial_[0]->bc_model();
  // const std::vector<double>& bc_value = bcs_trial_[0]->bc_value();

  if (k_ != Teuchos::null) k_->ScatterMasterToGhosted("face");

  CompositeVectorSpace cvs;
  cvs.SetMesh(mesh_)->SetGhosted(true)->AddComponent("face", AmanziMesh::Entity_kind::FACE, 2);
  CompositeVector wgt_sideflux_cv(cvs);

  Epetra_MultiVector& wgt_sideflux = *wgt_sideflux_cv.ViewComponent("face", true);
  Epetra_MultiVector& flux_data = *flux->ViewComponent("face", true);

  u->ScatterMasterToGhosted("cell");
  // OneSidedFluxCorrections_(0, u, sideflux_cv);
  OneSidedWeightFluxes_(0, *u, wgt_sideflux_cv);

  int c1, c2, dir;

  for (int f = 0; f < nfaces_owned; ++f) {
    if (bc_model[f] == OPERATOR_BC_DIRICHLET || bc_model[f] == OPERATOR_BC_NEUMANN) {
      auto cells = mesh_->getFaceCells(f);
      mesh_->getFaceNormal(f, cells[0], &dir);
      flux_data[0][f] = wgt_sideflux[0][f] * dir;
      // } else if (bc_model[f] == OPERATOR_BC_NEUMANN) {
      //   flux_data[0][f] = bc_value[f] * mesh_->getFaceArea(f);
    } else if (bc_model[f] == OPERATOR_BC_NONE) {
      auto cells = mesh_->getFaceCells(f);
      OrderCellsByGlobalId_(cells, c1, c2);
      mesh_->getFaceNormal(f, c1, &dir);

      double wg1 = wgt_sideflux[0][f];
      double wg2 = wgt_sideflux[1][f];

      if (cells.size() == 2) flux_data[0][f] = 0.5 * (wg1 - wg2) * dir;
      else flux_data[0][f] = dir * wg1;
    }
  }
}


/* ******************************************************************
* Order cells by their global ids. Returns 1 if cells were swapped.
****************************************************************** */
int
PDE_DiffusionNLFV::OrderCellsByGlobalId_(const AmanziMesh::cEntity_ID_View& cells, int& c1, int& c2)
{
  c1 = cells[0];
  c2 = -1;

  int ncells = cells.size();
  if (ncells == 1) return 0;

  c2 = cells[1];
  if (mesh_->getMap(AmanziMesh::Entity_kind::CELL, true).GID(c1) >
      mesh_->getMap(AmanziMesh::Entity_kind::CELL, true).GID(c2)) {
    int c(c1);
    c1 = c2;
    c2 = c;
    return 1;
  }

  return 0;
}

} // namespace Operators
} // namespace Amanzi
