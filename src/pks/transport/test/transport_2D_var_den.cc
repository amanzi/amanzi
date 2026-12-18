/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Konstantin Lipnikov (lipnikov@lanl.gov)
*/

#include <iostream>
#include <cstdlib>
#include <cmath>
#include <vector>

// TPLs
#include "Teuchos_ParameterList.hpp"
#include "Teuchos_RCP.hpp"
#include "Teuchos_ParameterXMLFileReader.hpp"
#include "Teuchos_XMLParameterListHelpers.hpp"
#include "UnitTest++.h"

// Amanzi
#include "GMVMesh.hh"
#include "MeshFactory.hh"
#include "MeshAudit.hh"
#include "State.hh"
#include "IO.hh"

// Transport
#include "TransportExplicit_PK.hh"


TEST(ADVANCE_WITH_2D_MESH)
{
  using namespace Teuchos;
  using namespace Amanzi;
  using namespace Amanzi::AmanziMesh;
  using namespace Amanzi::Transport;
  using namespace Amanzi::AmanziGeometry;

  std::cout << "Test: 2D transport on a square mesh for long time" << std::endl;
#ifdef HAVE_MPI
  Comm_ptr_type comm = Amanzi::getDefaultComm();
#else
  Epetra_SerialComm* comm = new Epetra_SerialComm();
#endif

  /* read parameter list */
  std::string xmlFileName = "test/transport_2D_var_den.xml";
  Teuchos::RCP<Teuchos::ParameterList> plist = Teuchos::getParametersFromXmlFile(xmlFileName);

  /* create a mesh framework */
  ParameterList region_list = plist->get<Teuchos::ParameterList>("regions");
  Teuchos::RCP<Amanzi::AmanziGeometry::GeometricModel> gm =
    Teuchos::rcp(new Amanzi::AmanziGeometry::GeometricModel(2, region_list, *comm));

  MeshFactory meshfactory(comm, gm);
  meshfactory.set_preference(Preference({ Framework::MSTK }));
  RCP<const Mesh> mesh = meshfactory.create("test/rect2D_50x50_ss.exo");

  /* create a simple state and populate it */
  Amanzi::VerboseObject::global_hide_line_prefix = false;

  std::vector<std::string> component_names;
  component_names.push_back("Component 0");

  Teuchos::ParameterList state_list = plist->sublist("state");
  RCP<State> S = rcp(new State(state_list));
  S->RegisterDomainMesh(rcp_const_cast<Mesh>(mesh));

  std::cout<<state_list.sublist("verbose object");
  
  Teuchos::RCP<Amanzi::VerboseObject> vo = Teuchos::rcp(new Amanzi::VerboseObject("Test", state_list));
  
  TransportExplicit_PK TPK(plist, S, "transport", component_names);
  TPK.Setup();
  S->Setup();
  S->InitializeFields();
  S->InitializeEvaluators();
  S->set_time(0.0);
  S->set_intermediate_time(0.0);

  /* modify the default state for the problem at hand */
  std::string passwd("state");
  auto& flux = *S->GetW<CompositeVector>("molar_flow_rate", "molar_flow_rate").ViewComponent("face");
  auto& den_c = *S->GetW<CompositeVector>("molar_density_liquid", "molar_density_liquid").ViewComponent("cell");

  AmanziGeometry::Point velocity(1.0, 0.5);
  int nfaces_owned =
    mesh->getNumEntities(AmanziMesh::Entity_kind::FACE, AmanziMesh::Parallel_kind::OWNED);
  int ncells_owned =
    mesh->getNumEntities(AmanziMesh::Entity_kind::CELL, AmanziMesh::Parallel_kind::OWNED);
  
  for (int f = 0; f < nfaces_owned; f++) {
    const AmanziGeometry::Point& normal = mesh->getFaceNormal(f);
    auto cells = mesh->getFaceCells(f);    
    int ncells = cells.size();
    double face_value = 0.0;
    int count = 0;
    for (int n = 0; n < ncells; n++) {
      if (cells[n] < ncells_owned) {
        count++;
        face_value += den_c[0][cells[n]];
      }
    }
    double den_mean = face_value / count;

    flux[0][f] = den_mean * velocity * normal;
    
  }

  /* initialize a transport process kernel */
  TPK.Initialize();

  WriteStateStatistics(*S, *vo);

  /* advance the transport state */
  double t_old(0.0), t_new(0.0), dt;
  auto tcc =
    S->GetW<CompositeVector>("total_component_mole_frac", passwd).ViewComponent("cell");

  bool flag = true;
  while (t_new < 0.25) {
    dt = TPK.StableTimeStep(-1);
    t_new = t_old + dt;

    TPK.AdvanceStep(t_old, t_new);
    TPK.CommitStep(t_old, t_new, Tags::DEFAULT);

    t_old = t_new;

    if (t_new > 0.2 && flag) {
      flag = false;
      if (TPK.MyPID == 0) {
        GMV::open_data_file(*mesh, (std::string) "transport.gmv");
        GMV::start_data();
        GMV::write_cell_data(*tcc, 0, "Component_0");
        GMV::close_data_file();
      }
      break;
    }
  }

  WriteStateStatistics(*S, *vo);
  
  TPK.VV_CheckTracerBounds(*tcc, 0, 0.0, 1.0, Transport::TRANSPORT_LIMITER_TOLERANCE);
}
