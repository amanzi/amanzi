/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Konstantin Lipnikov (lipnikov@lanl.gov)
*/

/*
  The CPR preconditioner for TreeOperator.
*/

#include "Op_Cell_Cell.hh"
#include "Operator.hh"
#include "Operator_Factory.hh"
#include "PDE_Accumulation.hh"
#include "SuperMap.hh"
#include "TreeOperatorCPR.hh"

namespace Amanzi {
namespace Operators {

/* ******************************************************************
* Initialize multi-step operators
* We assume that all blocks are square and use the same mesh.
****************************************************************** */
void TreeOperatorCPR::Init(Teuchos::RCP<TreeOperator> op,
                           Teuchos::RCP<TreeOperator> op_ell)
{
  op_ = op;
  op_ell_ = op_ell->Clone();
  op_ell_->set_inverse_parameters(inv_ell_);

  op_ilu_ = op_->Clone();
  op_ilu_->set_inverse_parameters(inv_ilu_);

  // deep cloning of ops to before rescaling of matrices.
  int nblock = op_->get_col_size();

  for (int i = 0; i < nblock; ++i) {
    for (int j = 0; j < nblock; ++j) {
      auto block = op_ell_->get_operator_block(i, j);
      if (block.get()) {
        int index(0);
        for (auto ops : *block) {
          auto tmp = ops->DeepClone();
          block->OpReplace(tmp, index++);
        }
      }
    }
  }

  for (int i = 0; i < nblock; ++i) {
    for (int j = 0; j < nblock; ++j) {
      auto block = op_ilu_->get_operator_block(i, j);
      if (block.get()) {
        int index(0);
        for (auto ops : *block) {
          auto tmp = ops->DeepClone();
          block->OpReplace(tmp, index++);
        }
      }
    }
  }

  // extract diagonal 
  diag_.resize(nblock);

  for (int i = 0; i < nblock; ++i) {
    diag_[i].resize(nblock);
    for (int j = 0; j < nblock; ++j) {
      // assembling locks the structure of an operator; since we later add
      // more ops to op_ilu_ blocks, the diagonal is extracted from a clone.
      auto block = op_ilu_->get_operator_block(i, j)->Clone();
      block->SymbolicAssembleMatrix();
      block->AssembleMatrix();
      auto A = block->A();

      Epetra_Vector diagonal(A->DomainMap());
      auto cv = Teuchos::rcp(new CompositeVector(op_->get_operator_block(i, j)->DomainMap()));
      A->ExtractDiagonalCopy(diagonal);
      addFromSuperVector(*block->get_supermap(), diagonal, *cv);

      diag_[i][j] = cv;
    }
  }

  // add empty components
  int i0(0), j0(0);
  for (int i = 0; i < nblock; ++i) {
    for (int j = 0; j < nblock; ++j) {
      if (!diag_[i][j]->Map().SameAs(diag_[0][0]->Map())) {
        auto tmp(*diag_[i0][j0]);
        tmp.PutScalar(0.0);
        for (auto comp : *diag_[i][j]) {
          *tmp.ViewComponent(comp) = *diag_[i][j]->ViewComponent(comp);
        }
        diag_[i][j] = Teuchos::rcp(new CompositeVector(tmp));
      }
    }
  }

  // invert the block matrix with diagonals
  AMANZI_ASSERT(nblock == 2);
  for (auto comp : *diag_[i0][j0]) {
    auto& a00 = *diag_[0][0]->ViewComponent(comp);
    auto& a01 = *diag_[0][1]->ViewComponent(comp);
    auto& a10 = *diag_[1][0]->ViewComponent(comp);
    auto& a11 = *diag_[1][1]->ViewComponent(comp);

    int length = diag_[0][0]->size(comp);
    for (int n = 0; n < length; ++n) {
      double a = a00[0][n];
      double b = a11[0][n];
      double c = a10[0][n];
      double d = a01[0][n];

      double det = a * b - c * d;
      // det may vanish for components where the (1,1) diagonal is empty (faces).
      // The inverse below is currently disabled (identity scaling).
      (void)det;
      /*
      a00[0][n] = b / det;
      a11[0][n] = a / det;
      a10[0][n] = -c / det;
      a01[0][n] = -d / det;
      */

      a00[0][n] = 1.0;
      a11[0][n] = 1.0;
      a10[0][n] = 0.0;
      a01[0][n] = 0.0;
    }
  } 

  // we assume the the diagonal block (0,0) has the largest CVS
  auto schema = op_->get_operator_block(0, 0)->schema_row();
  auto mesh = op_->get_operator_block(0, 0)->Mesh();

  Operator_Factory factory;
  factory.set_mesh(mesh);
  factory.set_plist(Teuchos::rcpFromRef(plist_));
  factory.set_schema(schema);

  // compute inv(D) * A
  for (int i = 0; i < nblock; ++i) {
    for (int j = 0; j < nblock; ++j) {
      auto base = op_ilu_->get_operator_block(i, j);

      for (int k = 0; k < nblock; ++k) {
        auto block = op_->get_operator_block(k, j);
        if (block.get()) {
          if (k == i) { // scaling
            for (auto ops : *base) ops->Rescale(*diag_[i][k]);
          } else { // deep cloning and scaling
            for (auto ops : *block) {
              auto tmp = ops->DeepClone();
              tmp->Rescale(*diag_[i][k]);
              base->OpPushBack(tmp);
            }
          }
        }
      }

      // copy all blocks to sufficiently large operator
      auto base_new = factory.CreateFromSchema();
      op_ilu_->set_operator_block(i, j, base_new);
      for (auto ops : *base) base_new->OpPushBack(ops);
    }
  }

  // compute inv(D) * A
  for (int i = 0; i < nblock; ++i) {
    for (int j = 0; j < nblock; ++j) {
      auto base = op_ell_->get_operator_block(i, j);
      if (!base.get()) {
        base = factory.CreateFromSchema();
        op_ell_->set_operator_block(i, j, base);
      }

      for (int k = 0; k < nblock; ++k) {
        auto block = op_ell->get_operator_block(k, j);
        if (block.get()) {
          if (k == i) { // scaling
            for (auto ops : *base) ops->Rescale(*diag_[i][k]);
          } else { // deep cloning and scaling
            for (auto ops : *block) {
              auto tmp = ops->DeepClone();
              tmp->Rescale(*diag_[i][k]);
              base->OpPushBack(tmp);
            }
          }
        }
      }
    }
  }

  op_ell_->AssembleMatrix();
  op_ilu_->AssembleMatrix();
}


/* ******************************************************************
* Apply inverse
****************************************************************** */
int TreeOperatorCPR::ApplyInverse(const TreeVector& X, TreeVector& Y) const
{
  TreeVector Xr(X);
  int nblock = op_->get_col_size();
  for (int i = 0; i < nblock; ++i) {
    auto& Xi = *Xr.SubVector(i)->Data();
    Xi.Multiply(1.0, *X.SubVector(i)->Data(), *diag_[i][i], 0.0);
    for (int j = 0; j < nblock; ++j) {
      if (i != j) {
        Xi.Multiply(1.0, *X.SubVector(j)->Data(), *diag_[i][j], 1.0);
      }
    }
  }

  // Operators::Impl::TreeOperator_BlockDiagonalPreconditioner gs(*op_ell_);
  // Operators::Impl::TreeOperator_BlockTriangularPreconditioner gs(*op_ell_);
  // int ok = gs.ApplyInverse(Xr, Y);
  int ok = op_ell_->ApplyInverse(Xr, Y);

  TreeVector res(Y), Y2(Y);
  op_ilu_->Apply(Y, res);
  res.Update(1.0, Xr, -1.0);  // r = x - J * inv(J_ell) x

  ok = op_ilu_->ApplyInverse(res, Y2);
  Y.Update(1.0, Y2, 1.0);

  return ok;
}


/* ******************************************************************
* Create auxiliary data structures
****************************************************************** */
void TreeOperatorCPR::InitializeInverse()
{
  op_ell_->InitializeInverse();
  op_ilu_->InitializeInverse();
}


/* ******************************************************************
* Create structure of a global matrix.
****************************************************************** */
void TreeOperatorCPR::ComputeInverse()
{
  op_ell_->ComputeInverse();

  op_ilu_->AssembleMatrix();
  op_ilu_->InitializeInverse();
  op_ilu_->ComputeInverse();
}

} // namespace Operators
} // Amanzi

