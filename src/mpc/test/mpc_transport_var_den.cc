/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors:
*/

// Two runs of the transport MPC driver with a uniform molar density:
// constant-density and variable-density algorithms must give the
// same total component concentration.

#include <cmath>
#include <iostream>

#include <Epetra_MpiComm.h>
#include "Teuchos_ParameterList.hpp"
#include "Teuchos_XMLParameterListHelpers.hpp"
#include "UnitTest++.h"

#include "CycleDriver.hh"
#include "eos_reg.hh"
#include "GeometricModel.hh"
#include "IO.hh"
#include "Mesh.hh"
#include "MeshFactory.hh"
#include "PK_Factory.hh"
#include "PK.hh"
#include "pks_transport_reg.hh"
#include "State.hh"

namespace {

Teuchos::ParameterList
makeConstantFunction(double value)
{
  Teuchos::ParameterList flist;
  flist.sublist("function-constant").set<double>("value", value);
  return flist;
}

// scale constant value of the n-th dof of a composite function
void
scaleDofValue(Teuchos::ParameterList& flist, int dof, double factor)
{
  auto& val =
    flist.sublist("dof " + std::to_string(dof) + " function").sublist("function-constant");
  val.set<double>("value", val.get<double>("value") * factor);
}

} // namespace


TEST(MPC_DRIVER_TRANSPORT_VAR_DEN)
{
  using namespace Amanzi;
  using namespace Amanzi::AmanziMesh;

  auto comm = Amanzi::getDefaultComm();

  // create mesh
  auto glist0 = Teuchos::getParametersFromXmlFile("test/mpc_transport.xml");
  auto region_list = glist0->get<Teuchos::ParameterList>("regions");
  auto gm = Teuchos::rcp(new AmanziGeometry::GeometricModel(2, region_list, *comm));

  Preference pref;
  pref.clear();
  pref.push_back(Framework::MSTK);

  MeshFactory meshfactory(comm, gm);
  meshfactory.set_preference(pref);
  Teuchos::RCP<Mesh> mesh = meshfactory.create("test/mpc_transport_mesh_10x10.exo");
  AMANZI_ASSERT(!mesh.is_null());

  Amanzi::ObservationData obs_data;
  std::vector<Teuchos::RCP<State>> states;

  for (int run = 0; run < 2; ++run) {
    bool constant_density = (run == 0);

    // modify the input list on the fly
    auto plist = Teuchos::getParametersFromXmlFile("test/mpc_transport.xml");
    plist->sublist("PKs")
      .sublist("transport")
      .set<bool>("use constant molar density", constant_density);

    // limit the number of time steps to 5
    auto& tp_list = plist->sublist("cycle driver").sublist("time periods").sublist("TP 0");
    tp_list.set<int>("maximum cycle number", 5);
    tp_list.set<double>("maximum timestep", 1.0);

    // distinguish output of the two runs
    plist->sublist("checkpoint data")
      .set<std::string>("file name base",
                        constant_density ? "chk_transport_cd" : "chk_transport_vd");
    plist->sublist("visualization data")
      .set<std::string>("file name base",
                        constant_density ? "plot_transport_cd" : "plot_transport_vd");

    if (!constant_density) {
      // non-trivial molar density; the variable-density algorithm solves for
      // mole fractions, so the initial data and flow rate are rescaled; boundary
      // concentrations are converted to mole fractions by the PK
      const double n_l = 55555.0;
      auto& state_list = plist->sublist("state");
      auto& den = state_list.sublist("evaluators").sublist("molar_density_liquid");
      den.set<std::string>("evaluator type", "independent variable");
      den.set<std::string>("units", "mol/m^3");
      auto& dom = den.sublist("function").sublist("domain");
      dom.set<std::string>("region", "Computational domain");
      dom.set<std::string>("component", "cell");
      dom.sublist("function") = makeConstantFunction(n_l);

      // initial mole fractions: concentrations divided by density
      auto& ics = state_list.sublist("initial conditions");
      ics.sublist("total_component_mole_fraction") = ics.sublist("total_component_concentration");
      auto& xf = ics.sublist("total_component_mole_fraction")
                   .sublist("function")
                   .sublist("Computational domain")
                   .sublist("function");
      for (int dof = 1; dof <= 2; ++dof) scaleDofValue(xf, dof, 1.0 / n_l);

      // molar flow rate: volumetric flow rate times density
      ics.sublist("molar_flow_rate") = ics.sublist("volumetric_flow_rate");
      auto& qf = ics.sublist("molar_flow_rate")
                   .sublist("function")
                   .sublist("All domain")
                   .sublist("function");
      for (int dof = 1; dof <= 2; ++dof) scaleDofValue(qf, dof, n_l);
    }

    auto S = Teuchos::rcp(new Amanzi::State(plist->sublist("state")));
    S->RegisterMesh("domain", mesh);

    Amanzi::CycleDriver cd(plist, S, comm, obs_data);
    cd.Go();
    states.push_back(S);

    WriteStateStatistics(*S);
  }

  // compare total component concentrations
  int ncells = mesh->getNumEntities(Entity_kind::CELL, Parallel_kind::OWNED);
  const auto& tcc1 =
    *states[0]->Get<CompositeVector>("total_component_concentration").ViewComponent("cell");
  const auto& tcc2 =
    *states[1]->Get<CompositeVector>("total_component_concentration").ViewComponent("cell");

  double err(0.0), norm(0.0);
  for (int c = 0; c < ncells; ++c) {
    for (int i = 0; i < 2; ++i) {
      err = std::max(err, std::fabs(tcc1[i][c] - tcc2[i][c]));
      norm = std::max(norm, std::fabs(tcc1[i][c]));
    }
  }
  std::cout << "max difference in tcc: " << err << ", max tcc: " << norm << std::endl;
  CHECK(norm > 0.0);
  CHECK(err <= 1e-10 * norm);
}
