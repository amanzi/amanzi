/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors:
*/

/*
  Chemistry PK

  Time-dependent test of the Amanzi chemistry PK with the quartz equilibrium
  constant of Manning (1994) in single-phase water.
*/

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <UnitTest++.h>

#include "Teuchos_RCP.hpp"
#include "Teuchos_ParameterList.hpp"
#include "Teuchos_XMLParameterListHelpers.hpp"

#include "dbc.hh"
#include "errors.hh"
#include "exceptions.hh"
#include "MeshFactory.hh"
#include "State.hh"
#include "TreeVector.hh"

#include "Amanzi_PK.hh"
#include "SecondarySpecies.hh"

namespace ac = Amanzi::AmanziChemistry;
namespace ag = Amanzi::AmanziGeometry;
namespace am = Amanzi::AmanziMesh;

using CV_t = Amanzi::CompositeVector;


/* ******************************************************************
* Water density [kg/m^3] along the saturation line, piecewise linear in T [K]
****************************************************************** */
double
Density(double T)
{
  static const double Ts[] = { 300.0, 400.0, 500.0, 600.0 };
  static const double rhos[] = { 996.5, 937.5, 831.3, 650.0 };
  for (int i = 0; i < 3; ++i) {
    if (T <= Ts[i + 1] || i == 2) {
      return rhos[i] + (rhos[i + 1] - rhos[i]) * (T - Ts[i]) / (Ts[i + 1] - Ts[i]);
    }
  }
  return rhos[3];
}


/* ******************************************************************
 * phase 1: the initial profile starts nearly silica-free, quartz dissolves
 * phase 2: heating increases the solubility, quartz dissolves
 * phase 3: cooling returns the initial profile, quartz precipitates
****************************************************************** */
struct Phase {
  std::string name;
  double dT;
  double dvf_sign; // expected sign of change of the quartz volume fraction
};


/* ******************************************************************
* Time-dependent test: quartz solubility of Manning (1994) in single-phase
* water. Temperature and water density vary from cell to cell and are changed
* during the simulation (heating and cooling). In each cell, the solution
* relaxes to the equilibrium concentration given by the model.
****************************************************************** */
TEST(QUARTZ_MANNING_HEATING_COOLING)
{
  const int ncells = 10;
  const double porosity = 0.4; // see the state evaluators in the xml file
  const double quartz_molar_volume = 2.2688e-5; // [m^3/mol]

  auto glist = Teuchos::getParametersFromXmlFile("test/chemistry_quartz_manning.xml");

  auto comm = Amanzi::getCommSelf();
  auto gm = Teuchos::rcp(new ag::GeometricModel(3, glist->sublist("regions"), *comm));

  am::MeshFactory meshfactory(comm, gm);
  meshfactory.set_preference(am::Preference({ am::Framework::SIMPLE }));
  auto mesh = meshfactory.create(0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1, 1, ncells);

  auto S = Teuchos::rcp(new Amanzi::State(glist->sublist("state")));
  S->RegisterDomainMesh(mesh);

  // temperature is optional for the chemistry PK; we register it here
  S->Require<CV_t, Amanzi::CompositeVectorSpace>(
     "temperature", Amanzi::Tags::DEFAULT, "temperature")
    .SetMesh(mesh)
    ->SetGhosted(false)
    ->AddComponent("cell", am::Entity_kind::CELL, 1);

  // temperature profile [K] in cell c shifted by dT
  auto temperature = [&](int c, double dT) { return 300.0 + dT + 300.0 * (c + 0.5) / ncells; };

  // temperature and density fields
  auto set_temperature_and_density = [&](double dT) {
    auto& T =
      *S->GetW<CV_t>("temperature", Amanzi::Tags::DEFAULT, "temperature").ViewComponent("cell");
    auto& rho = *S->GetW<CV_t>("mass_density_liquid", Amanzi::Tags::DEFAULT, "mass_density_liquid")
                   .ViewComponent("cell");
    for (int c = 0; c < ncells; ++c) {
      T[0][c] = temperature(c, dT);
      rho[0][c] = Density(T[0][c]);
    }
  };

  // PK; AdvanceStep() writes the primary variable to the solution vector
  auto pk_tree = glist->sublist("PK tree").sublist("chemistry");
  auto soln = Teuchos::rcp(new Amanzi::TreeVector());
  ac::Amanzi_PK cpk(pk_tree, glist, S, soln);
  cpk.parseParameterList();
  cpk.Setup();
  S->Setup();

  set_temperature_and_density(0.0);
  S->GetRecordW("temperature", "temperature").set_initialized();

  S->InitializeFields();
  S->InitializeEvaluators();
  cpk.Initialize();
  S->set_time(0.0);

  // InitializeFields() resets the density evaluator to its constant value
  set_temperature_and_density(0.0);

  // field views
  const auto& tcc =
    *S->Get<CV_t>("total_component_concentration", Amanzi::Tags::NEXT).ViewComponent("cell");
  const auto& vf = *S->Get<CV_t>("mineral_volume_fractions").ViewComponent("cell");
  const auto& free_ion = *S->Get<CV_t>("free_ion_species").ViewComponent("cell");
  const auto& gamma = *S->Get<CV_t>("primary_activity_coeff").ViewComponent("cell");

  // molality of SiO2(aq); the "unit" activity model gives gamma = 1 for the neutral species
  auto molality = [&](int c) { return free_ion[0][c] * gamma[0][c]; };

  // silica per unit bulk volume, [mol/m^3]: dissolved + mineral
  auto inventory = [&](int c) {
    return porosity * 1000.0 * tcc[0][c] + vf[0][c] / quartz_molar_volume;
  };

  // equilibrium molality of SiO2(aq) in cell c for the temperature shift dT
  auto equilibrium = [&](int c, double dT) {
    double T = temperature(c, dT);
    return std::pow(10.0, ac::SecondarySpecies::LogKQuartzManning(T, Density(T)));
  };

  // growing time steps, [s]; the total time is much longer than the relaxation time
  std::vector<double> dts = { 1e3, 1e4, 1e5, 1e6, 1e6, 1e7, 1e7, 1e7 };
  double time = 0.0;
  bool failed = false;

  std::vector<Phase> phases = { { "initial", 0.0, -1.0 },
                                { "heating", 50.0, -1.0 },
                                { "cooling", 0.0, +1.0 } };

  for (const auto& phase : phases) {
    std::vector<double> inventory_old(ncells), vf_old(ncells);
    for (int c = 0; c < ncells; ++c) {
      inventory_old[c] = inventory(c);
      vf_old[c] = vf[0][c];
    }

    set_temperature_and_density(phase.dT);
    for (double dt : dts) {
      failed |= cpk.AdvanceStep(time, time + dt, false);
      cpk.CommitStep(time, time + dt, Amanzi::Tags::NEXT);
      time += dt;
    }
    CHECK(!failed);

    for (int c = 0; c < ncells; ++c) {
      // equilibrium with the quartz solubility of Manning (1994) at local T and density
      CHECK_CLOSE(1.0, molality(c) / equilibrium(c, phase.dT), 1e-6);

      // dissolution decreases and precipitation increases the mineral
      CHECK(phase.dvf_sign * (vf[0][c] - vf_old[c]) > 0.0);

      // mass of silica (aqueous + mineral) is conserved at fixed density and porosity
      CHECK_CLOSE(1.0, inventory(c) / inventory_old[c], 1e-10);
    }
  }
}
