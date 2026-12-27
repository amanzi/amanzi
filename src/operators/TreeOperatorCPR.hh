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

#ifndef AMANZI_TREE_OPERATOR_CPR_HH_
#define AMANZI_TREE_OPERATOR_CPR_HH_

#include "Teuchos_RCP.hpp"

#include "TreeOperator.hh"

namespace Amanzi {
namespace Operators {

class TreeOperatorCPR {
 public:
  TreeOperatorCPR(Teuchos::ParameterList plist,
                  Teuchos::ParameterList& inv_ell,
                  Teuchos::ParameterList& inv_ilu)
   : plist_(plist), inv_ell_(inv_ell), inv_ilu_(inv_ilu) {};

  void Init(Teuchos::RCP<TreeOperator> op,
            Teuchos::RCP<TreeOperator> op_ell);

  int Apply(const TreeVector& X, TreeVector& Y) const {
    Exceptions::amanzi_throw("CPR preconditioner does not implement Apply()");
    return 1;
  }

  int ApplyInverse(const TreeVector& X, TreeVector& Y) const;

  void InitializeInverse();

  void ComputeInverse();

 private:
  Teuchos::ParameterList plist_;

  Teuchos::ParameterList inv_ell_, inv_ilu_;
  Teuchos::RCP<TreeOperator> op_, op_ell_, op_ilu_;
  std::vector<std::vector<Teuchos::RCP<CompositeVector>>> diag_;
};

} // namespace Operators
} // Amanzi

#endif
