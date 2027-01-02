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

  PDE_DiffusionNLFVwithBndFaces implements the PDE_Diffusion interface
  using nonlinear finite volumes.
*/

#ifndef AMANZI_OPERATOR_PDE_DIFFUSION_NLFVwithBndFaces_HH_
#define AMANZI_OPERATOR_PDE_DIFFUSION_NLFVwithBndFaces_HH_

#include <string>
#include <vector>

// TPLs
#include "Epetra_IntVector.h"
#include "Ifpack.h"
#include "Teuchos_RCP.hpp"

// Amanzi
#include "CompositeVector.hh"
#include "DenseMatrix.hh"
#include "Preconditioner.hh"

#include "PDE_Diffusion.hh"

namespace Amanzi {
namespace Operators {

class BCs;

class PDE_DiffusionNLFVwithBndFaces : public virtual PDE_Diffusion {
 public:
  PDE_DiffusionNLFVwithBndFaces(Teuchos::ParameterList& plist,
                                const Teuchos::RCP<Operator>& global_op)
    : PDE_Diffusion(global_op), stencil_initialized_(false)
  {
    pde_type_ = PDE_DIFFUSION_NLFVFACES;
    Init_(plist);
    shift_ = 0.0;
  }

  PDE_DiffusionNLFVwithBndFaces(Teuchos::ParameterList& plist,
                                const Teuchos::RCP<const AmanziMesh::Mesh>& mesh)
    : PDE_Diffusion(mesh), stencil_initialized_(false)
  {
    pde_type_ = PDE_DIFFUSION_NLFVFACES;
    Init_(plist);
    shift_ = 0.0;
  }

  PDE_DiffusionNLFVwithBndFaces(Teuchos::ParameterList& plist,
                                const Teuchos::RCP<AmanziMesh::Mesh>& mesh)
    : PDE_Diffusion(mesh), stencil_initialized_(false)
  {
    pde_type_ = PDE_DIFFUSION_NLFVFACES;
    Init_(plist);
    shift_ = 0.0;
  }

  // main virtual members
  // -- setup
  using PDE_Diffusion::Setup;
  virtual void SetTensorCoefficient(
    const Teuchos::RCP<const std::vector<WhetStone::Tensor>>& K) override
  {
    K_ = K;
  }
  virtual void SetScalarCoefficient(const Teuchos::RCP<const CompositeVector>& k,
                                    const Teuchos::RCP<const CompositeVector>& dkdp) override;

  // -- create an operator
  virtual void UpdateMatrices(const Teuchos::Ptr<const CompositeVector>& flux,
                              const Teuchos::Ptr<const CompositeVector>& u) override;

  virtual void UpdateMatricesNewtonCorrection(const Teuchos::Ptr<const CompositeVector>& flux,
                                              const Teuchos::Ptr<const CompositeVector>& u,
                                              double scalar_limiter) override;

  virtual void UpdateMatricesNewtonCorrection(
    const Teuchos::Ptr<const CompositeVector>& flux,
    const Teuchos::Ptr<const CompositeVector>& u,
    const Teuchos::Ptr<const CompositeVector>& factor) override;

  // -- after solving the problem: postrocessing
  virtual void UpdateFlux(const Teuchos::Ptr<const CompositeVector>& u,
                          const Teuchos::Ptr<CompositeVector>& flux) override;

  // -- modify an operator
  virtual void ApplyBCs(bool primary, bool eliminate, bool essential_eqn) override;
  virtual void ModifyMatrices(const CompositeVector& u) override { AMANZI_ASSERT(false); }
  virtual void ScaleMassMatrices(double s) override { AMANZI_ASSERT(false); }

  // -- interface to solvers for treating nonlinear BCs.
  virtual double ComputeTransmissibility(int f) const override { return 0.0; }
  virtual double ComputeGravityFlux(int f) const override { return 0.0; }

 protected:
  // virtual functions for derived clases
  // -- processing of control parameters
  void Init_(Teuchos::ParameterList& plist);
  // -- solution can be modified on boundary faces. This reflects specifics
  //    of nonlinear FV schemes, see implementation in the derived classes.
  // virtual double MapBoundaryValue_(int f, double u) { return u; }

 protected:
  void InitStencils_();
  void OneSidedFluxCorrections_(int i0, const CompositeVector& u, CompositeVector& sideflux);
  void OneSidedWeightFluxes_(int i0, const CompositeVector& u, CompositeVector& sideflux);
  int OrderCellsByGlobalId_(const AmanziMesh::cEntity_ID_View& cells, int& c1, int& c2);
  int NLTPFAContributions_(int f, double& tc1, double& tc2,  double& tc3, double& tc4);
  void NewtonCorrectionBndFace_(int i, double vmod, int bc, WhetStone::DenseMatrix& Aface);

 protected:
  int dim_, manifold_dim_;
  int newton_correction_;

  double shift_;
  bool stencil_initialized_;
  Teuchos::RCP<CompositeVector> stencil_data_;
  std::vector<Teuchos::RCP<Epetra_IntVector>> stencil_faces_;
  std::vector<Teuchos::RCP<Epetra_IntVector>> stencil_cells_;
};

} // namespace Operators
} // namespace Amanzi

#endif
