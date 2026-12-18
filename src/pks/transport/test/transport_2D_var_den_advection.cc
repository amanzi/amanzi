/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Daniil Svyatsky (dasvyat@lanl.gov)
*/

/*
  Transport PK

  Variable density transport, Case A: pure advection along a density
  gradient (no diffusion, no dispersion, zero inflow).

    n_l(x) = 50000 (1 + x)            [mol/m^3]
    qm     = (15000, 0)               [mol/m^2/s], uniform => div(qm) = 0
    u(x)   = qm / (phi n_l) = 1/(1+x) [m/s],  phi = 0.3, s = 1

  Since div(qm) = 0 and n_l is constant in time, the mole fraction X is
  carried along characteristics without change:
    (1+x)^2 / 2 = (1+xi)^2 / 2 + t   =>   xi = sqrt((1+x)^2 - 2t) - 1
    X(x,t) = X0(xi)  if xi >= 0,   X(x,t) = 0 otherwise (zero inflow).

  Checks: discrete div(qm), n_l field, C = n_l X, solute mass conservation,
  bounds, y-independence, pulse centroid, L1 convergence rate.
*/

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <vector>

// TPLs
#include "Teuchos_ParameterList.hpp"
#include "Teuchos_RCP.hpp"
#include "Teuchos_ParameterXMLFileReader.hpp"
#include "Teuchos_XMLParameterListHelpers.hpp"
#include "UnitTest++.h"

// Amanzi
#include "AmanziComm.hh"
#include "LeastSquare.hh"
#include "MeshFactory.hh"
#include "State.hh"

// Transport
#include "TransportExplicit_PK.hh"

namespace {

// problem parameters (must match transport_2D_var_den_advection.xml)
const double kPhi = 0.3;
const double kN0 = 50000.0; // n_l = kN0 (1 + x)
const double kQx = 15000.0; // molar flux, x-component
const double kAmp = 0.01;   // pulse amplitude [mol/mol]
const double kX0 = 0.25;    // pulse center at t = 0
const double kSigma = 0.04; // pulse width
const double kTfinal = 0.5;

double
molarDensity(double x)
{
  return kN0 * (1.0 + x);
}

double
initialMoleFraction(double x)
{
  double z = (x - kX0) / kSigma;
  return kAmp * std::exp(-0.5 * z * z);
}

double
exactMoleFraction(double x, double t)
{
  double r = (1.0 + x) * (1.0 + x) - 2.0 * t;
  if (r < 1.0) return 0.0; // characteristic starts at the inflow boundary
  return initialMoleFraction(std::sqrt(r) - 1.0);
}

struct CaseAResult {
  double h;
  double L1;
  double centroid_err;
};


/* ****************************************************************
* Run Case A on an nx x 2 mesh with the given spatial order.
**************************************************************** */
CaseAResult
runCaseA(int nx, int order)
{
  using namespace Teuchos;
  using namespace Amanzi;
  using namespace Amanzi::AmanziMesh;
  using namespace Amanzi::Transport;
  using namespace Amanzi::AmanziGeometry;

  Comm_ptr_type comm = Amanzi::getDefaultComm();
  int MyPID = comm->MyPID();
  bool serial = (comm->NumProc() == 1);

  // read and modify parameter list
  auto plist = Teuchos::getParametersFromXmlFile("test/transport_2D_var_den_advection.xml");
  auto& tp_list = plist->sublist("PKs").sublist("transport");
  tp_list.set<int>("spatial discretization order", order);
  tp_list.set<int>("temporal discretization order", order);

  // mesh: [0,1] x [0,0.1], nx x 2 cells
  ParameterList region_list = plist->sublist("regions");
  auto gm = Teuchos::rcp(new GeometricModel(2, region_list, *comm));

  MeshFactory meshfactory(comm, gm);
  meshfactory.set_preference(Preference({ Framework::MSTK }));
  RCP<const Mesh> mesh = meshfactory.create(0.0, 0.0, 1.0, 0.1, nx, 2);

  int ncells_owned = mesh->getNumEntities(Entity_kind::CELL, Parallel_kind::OWNED);
  int ncells_all = mesh->getNumEntities(Entity_kind::CELL, Parallel_kind::ALL);
  int nfaces_all = mesh->getNumEntities(Entity_kind::FACE, Parallel_kind::ALL);
  double h = 1.0 / nx;

  // state and PK
  Amanzi::VerboseObject::global_hide_line_prefix = true;

  std::vector<std::string> component_names = { "Component 0" };

  ParameterList state_list = plist->sublist("state");
  RCP<State> S = rcp(new State(state_list));
  S->RegisterDomainMesh(rcp_const_cast<Mesh>(mesh));

  TransportExplicit_PK TPK(plist, S, "transport", component_names);
  TPK.Setup();
  S->Setup();
  S->InitializeFields();
  S->InitializeEvaluators();
  S->set_time(0.0);
  S->set_initial_time(0.0);
  S->set_intermediate_time(0.0);

  // check 1: molar density field
  const auto& n_l = *S->Get<CompositeVector>("molar_density_liquid").ViewComponent("cell");
  double err_nl(0.0);
  for (int c = 0; c < ncells_owned; c++) {
    double x = mesh->getCellCentroid(c)[0];
    err_nl = std::max(err_nl, std::fabs(n_l[0][c] - molarDensity(x)) / molarDensity(x));
  }
  CHECK(err_nl < 1e-12);

  // molar flux qm.n on all faces (normal is area weighted)
  AmanziGeometry::Point qm(kQx, 0.0);
  auto& flux =
    *S->GetW<CompositeVector>("molar_flow_rate", "molar_flow_rate").ViewComponent("face", true);
  for (int f = 0; f < nfaces_all; f++) {
    flux[0][f] = qm * mesh->getFaceNormal(f);
  }

  // check 2: discrete divergence of the molar flux
  double div_max(0.0);
  for (int c = 0; c < ncells_owned; c++) {
    const auto& [faces, dirs] = mesh->getCellFacesAndDirections(c);
    double div(0.0);
    for (int i = 0; i < faces.size(); i++) div += flux[0][faces[i]] * dirs[i];
    div_max = std::max(div_max, std::fabs(div));
  }
  CHECK(div_max < 1e-10 * kQx * 0.1);

  // initial mole fraction at cell centroids
  auto& tcc =
    *S->GetW<CompositeVector>("total_component_mole_frac", "state").ViewComponent("cell", true);
  for (int c = 0; c < ncells_all; c++) {
    tcc[0][c] = initialMoleFraction(mesh->getCellCentroid(c)[0]);
  }

  TPK.Initialize();

  // solute mass M = sum wc X vol, wc = phi s n_l
  auto computeMass = [&]() {
    S->GetEvaluator("water_content").Update(*S, "test");
    const auto& wc = *S->Get<CompositeVector>("water_content").ViewComponent("cell");
    const auto& X = *S->Get<CompositeVector>("total_component_mole_frac").ViewComponent("cell");
    double mass(0.0), tmp;
    for (int c = 0; c < ncells_owned; c++) mass += wc[0][c] * X[0][c] * mesh->getCellVolume(c);
    tmp = mass;
    comm->SumAll(&tmp, &mass, 1);
    return mass;
  };
  double mass0 = computeMass();

  // advance to the final time
  int nsteps(0);
  double t_old(0.0), t_new(0.0), dt;
  while (t_old < kTfinal - 1e-12) {
    dt = std::min(TPK.StableTimeStep(-1), kTfinal - t_old);
    t_new = t_old + dt;

    S->set_initial_time(t_old);
    S->set_intermediate_time(t_old);
    S->set_final_time(t_new);

    TPK.AdvanceStep(t_old, t_new);
    TPK.CommitStep(t_old, t_new, Tags::DEFAULT);

    t_old = t_new;
    nsteps++;
  }

  // final fields
  const auto& X = *S->Get<CompositeVector>("total_component_mole_frac").ViewComponent("cell");
  const auto& C = *S->Get<CompositeVector>("total_component_concentration").ViewComponent("cell");
  const auto& wc = *S->Get<CompositeVector>("water_content").ViewComponent("cell");

  // check 3: mass conservation (pulse stays inside, inflow is zero)
  double mass1 = computeMass();
  double mass_err = std::fabs(mass1 - mass0) / mass0;
  CHECK(mass_err < 1e-10);

  // check 4: C = n_l X, bounds, L1 error and first moments
  double C_err(0.0), Xmin(1e+99), Xmax(-1e+99), L1(0.0);
  double m0_num(0.0), m1_num(0.0), m0_ex(0.0), m1_ex(0.0);
  std::map<int, std::vector<double>> columns; // ix -> values in the two rows

  for (int c = 0; c < ncells_owned; c++) {
    const auto& xc = mesh->getCellCentroid(c);
    double vol = mesh->getCellVolume(c);
    double Xex = exactMoleFraction(xc[0], kTfinal);

    C_err = std::max(C_err, std::fabs(C[0][c] - n_l[0][c] * X[0][c]));
    Xmin = std::min(Xmin, X[0][c]);
    Xmax = std::max(Xmax, X[0][c]);
    L1 += std::fabs(X[0][c] - Xex) * vol;

    double w = wc[0][c] * vol;
    m0_num += w * X[0][c];
    m1_num += w * X[0][c] * xc[0];
    m0_ex += w * Xex;
    m1_ex += w * Xex * xc[0];

    if (serial) columns[(int)std::floor(xc[0] / h)].push_back(X[0][c]);
  }

  double tmp_in[5] = { L1, m0_num, m1_num, m0_ex, m1_ex }, tmp_out[5];
  comm->SumAll(tmp_in, tmp_out, 5);
  L1 = tmp_out[0];
  double centroid_num = tmp_out[2] / tmp_out[1];
  double centroid_ex = tmp_out[4] / tmp_out[3];
  double centroid_err = std::fabs(centroid_num - centroid_ex);

  double tmp = Xmin;
  comm->MinAll(&tmp, &Xmin, 1);
  tmp = Xmax;
  comm->MaxAll(&tmp, &Xmax, 1);
  tmp = C_err;
  comm->MaxAll(&tmp, &C_err, 1);

  // limiters keep extrema up to round-off
  CHECK(C_err < 1e-12 * kN0 * 2 * kAmp);
  CHECK(Xmin > -1e-8 * kAmp);
  CHECK(Xmax < kAmp * (1.0 + 1e-8));

  // check 5: solution does not depend on y
  double row_err(0.0);
  for (const auto& col : columns) {
    if (col.second.size() == 2)
      row_err = std::max(row_err, std::fabs(col.second[0] - col.second[1]));
  }
  CHECK(row_err < 1e-12 * kAmp);

  // check 6: pulse centroid. The scheme error is ~0.05h (first-order model).
  // Wrong physics is several cells off: a uniform mean density shifts the
  // centroid by ~0.02 (2h at nx=100), a uniform velocity u=1 by ~0.15.
  double centroid_tol = 0.5 * h;
  CHECK(centroid_err < centroid_tol);

  if (MyPID == 0) {
    printf("nx=%4d order=%d steps=%4d  L1=%9.3e  centroid num/exact=%7.4f/%7.4f  "
           "mass err=%8.1e  X min/max=%9.2e/%9.2e\n",
           nx,
           order,
           nsteps,
           L1,
           centroid_num,
           centroid_ex,
           mass_err,
           Xmin,
           Xmax);
  }

  return CaseAResult{ h, L1, centroid_err };
}


void
runConvergence(int order, double min_rate)
{
  std::vector<double> h, L1;
  for (int nx = 100; nx <= 400; nx *= 2) {
    auto res = runCaseA(nx, order);
    h.push_back(res.h);
    L1.push_back(res.L1);
  }

  double rate = Amanzi::Utils::bestLSfit(h, L1);
  if (Amanzi::getDefaultComm()->MyPID() == 0)
    printf("order=%d  L1 convergence rate=%5.2f (required > %4.2f)\n", order, rate, min_rate);
  // provisional thresholds. A Python model of the first-order scheme gives
  // a pre-asymptotic rate of 0.72 on these meshes; limiter clipping of the
  // Gaussian peak lowers the second-order rate. Calibrate after first runs.
  CHECK(rate > min_rate);
}

} // namespace


/* **************************************************************** */
TEST(VAR_DEN_ADVECTION_CASE_A_ORDER1)
{
  std::cout << "\nTest: variable density advection along a density gradient, order 1" << std::endl;
  runConvergence(1, 0.6);
}


TEST(VAR_DEN_ADVECTION_CASE_A_ORDER2)
{
  std::cout << "\nTest: variable density advection along a density gradient, order 2" << std::endl;
  runConvergence(2, 1.2);
}