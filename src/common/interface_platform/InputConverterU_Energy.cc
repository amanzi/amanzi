/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Konstantin Lipnikov (lipnikov@lanl.gov)
*/

/*
  Input Converter

*/

#include <algorithm>
#include <sstream>
#include <string>

//TPLs
#include <xercesc/dom/DOM.hpp>

// Amanzi's
#include "errors.hh"
#include "exceptions.hh"
#include "dbc.hh"

#include "InputConverterU.hh"
#include "InputConverterU_Defs.hh"

namespace Amanzi {
namespace AmanziInput {

XERCES_CPP_NAMESPACE_USE

/* ******************************************************************
* Create energy list.
****************************************************************** */
Teuchos::ParameterList
InputConverterU::TranslateEnergy_(const std::string& domain, const std::string& pk_model)
{
  Teuchos::ParameterList out_list;

  if (vo_->getVerbLevel() >= Teuchos::VERB_HIGH)
    *vo_->os() << "Translating energy, domain=" << domain << std::endl;

  MemoryManager mm;
  DOMNode* node;
  DOMElement* element;

  // process expert parameters
  bool flag;
  node = GetUniqueElementByTagsString_("unstructured_controls, unstr_energy_controls", flag);

  // create flow header
  out_list.set<std::string>("domain name", (domain == "matrix") ? "domain" : domain);

  // expert parameters
  bool include_potential(false);
  std::string pc_method("linearized_operator");
  std::string root("unstructured_controls, unstr_energy_controls");
  std::string root_ns("unstructured_controls, unstr_nonlinear_solver");

  node = GetUniqueElementByTagsString_(root + ", formulation", flag);
  if (flag) include_potential = (GetTextContentS_(node, "methalpy, enthalpy") == "methalpy");

  std::string disc_method("mfd-optimized_for_sparsity");
  node = GetUniqueElementByTagsString_(root + ", discretization_method", flag);
  if (flag) disc_method = mm.transcode(node->getTextContent());

  node = GetUniqueElementByTagsString_(root + ", preconditioning_strategy", flag);
  if (flag) pc_method = mm.transcode(node->getNodeName());

  std::string nonlinear_solver("nka");
  node = GetUniqueElementByTagsString_(root_ns, flag);
  element = static_cast<DOMElement*>(node);
  if (flag) nonlinear_solver = GetAttributeValueS_(element, "name", TYPE_NONE, false, "nka");

  bool modify_correction(false);
  node = GetUniqueElementByTagsString_(root_ns + ", modify_correction", flag);
  if (flag) modify_correction = GetTextContentL_(node);

  // insert operator sublist
  // -- diffusion
  out_list.sublist("operators") = TranslateDiffusionOperator_(
    disc_method, pc_method, nonlinear_solver, "standard-cell", "", domain, false, "energy");

  if (fracture_only_ && domain == "fracture") {
    auto& tmp = out_list.sublist("operators").sublist("diffusion operator");
    for (const auto& name : { "matrix", "preconditioner" }) {
      tmp.sublist(name).set<bool>("manifolds", true);
    }
  }

  if (disc_method == "fv-default") {
    out_list.sublist("operators").sublist("diffusion operator").sublist("conductivity")
      .set<std::string>("upwind method", "upwind: darcy velocity")
      .set<std::string>("upwind frequency", "every timestep")
      .sublist("upwind parameters")
      .set<double>("tolerance", 1e-12)
      .set<std::string>("method", "cell-based")
      .set<int>("polynomial order", 1)
      .set<std::string>("limiter", "Barth-Jespersen");
  }

  // -- advection
  auto& adv_list = out_list.sublist("operators").sublist("advection operator");
  if (fracture_network_ && domain != "fracture")
    adv_list.set<Teuchos::Array<std::string>>("fracture", fracture_regions_);
  if (!fracture_network_) adv_list.set<bool>("single domain", true);

  // insert thermal conductivity evaluator with the default values (no 2.2 support yet)
  Teuchos::ParameterList& thermal = out_list.sublist("thermal conductivity evaluator");

  double cv_l(0.0), cv_s(0.0);
  std::string prefix = (domain == "fracture") ? "fracture_network," : "";
  node = GetUniqueElementByTagsString_(prefix + "materials", flag);
  std::vector<DOMNode*> materials = GetChildren_(node, "material", flag);

  for (int i = 0; i < materials.size(); ++i) {
    std::string model_l, model_s;
    // thermal conductivity of liquid follows the EOS model for IAPWS95
    if (eos_iapws95_) {
      model_l = "iapws95";
    } else {
      node =
        GetUniqueElementByTagsString_(materials[i], "thermal_properties, liquid_conductivity", flag);
      if (flag) {
        model_l = GetAttributeValueS_(node, "model", "constant, liquid water, ideal gas");
        cv_l = GetAttributeValueD_(node, "value", TYPE_NUMERICAL, 0.0, DVAL_MAX, "W/m/K");
      }
    }

    node =
      GetUniqueElementByTagsString_(materials[i], "thermal_properties, solid_conductivity", flag);
    if (flag) {
      model_s = GetAttributeValueS_(node, "model", "constant, salt");
      cv_s = GetAttributeValueD_(node, "value", TYPE_NUMERICAL, 0.0, DVAL_MAX, "W/m/K");
    }

    node = GetUniqueElementByTagsString_(materials[i], "assigned_regions", flag);
    std::vector<std::string> regions = CharToStrings_(mm.transcode(node->getTextContent()));

    Teuchos::ParameterList& tmp = thermal.sublist("TCM_" + std::to_string(i));
    tmp.set<Teuchos::Array<std::string>>("regions", regions);

    if (pk_model == "two-phase energy") {
      tmp.set<std::string>("thermal conductivity type", "two-phase Peters-Lidard");
      tmp.set<double>("thermal conductivity of gas", 0.02)
        .set<double>("thermal conductivity of liquid", cv_l)
        .set<double>("thermal conductivity of rock", cv_s)
        .set<double>("reference temperature", 273.15)
        .set<double>("unsaturated alpha", 1.0)
        .set<double>("epsilon", 1.0e-10);
    } else {
      tmp.set<std::string>("thermal conductivity type", "one-phase polynomial");
      tmp.sublist("solid phase")
        .set<std::string>("eos type", model_s)
        .set<double>("reference conductivity", cv_s)
        .set<double>("reference temperature", 273.15);
      if (model_l == "iapws95") {
        auto& liquid = tmp.sublist("liquid phase");
        liquid.set<std::string>("eos type", model_l);
        if (eos_spline_)
          liquid.set<bool>(energy_ph_ ? "use iapws95 spline p/h" : "use iapws95 spline rho/T", true);
      } else {
        tmp.sublist("liquid phase")
          .set<std::string>("eos type", model_l)
          .set<double>("reference conductivity", cv_l)
          .set<double>("reference temperature", 273.15)
          .set<double>("Sutherland constant", ref_sutherland_);
      }
    }
  }

  out_list.sublist("fracture aperture models") = TranslateFAM_(domain);

  // insert time integrator
  std::string err_options("energy"),
    unstr_controls("unstructured_controls, unstr_transient_controls");

  if (pk_master_.find("energy") != pk_master_.end()) {
    out_list.sublist("time integrator") = TranslateTimeIntegrator_(err_options,
                                                                   nonlinear_solver,
                                                                   modify_correction,
                                                                   unstr_controls,
                                                                   TI_SOLVER,
                                                                   TI_TS_REDUCTION_FACTOR,
                                                                   TI_TS_INCREASE_FACTOR);
  }

  // insert boundary conditions and source terms
  out_list.sublist("boundary conditions") = TranslateEnergyBCs_(domain);
  out_list.sublist("source terms") = TranslateSources_(domain, "energy", "");

  // insert internal evaluators
  out_list.sublist("energy evaluator").set<bool>("include potential term", include_potential);
  out_list.sublist("energy evaluator").sublist("verbose object") =
    verb_list_.sublist("verbose object");

  out_list.sublist("enthalpy evaluator")
    .set<bool>("include work term", true)
    .set<bool>("include potential term", include_potential);
  out_list.sublist("enthalpy evaluator").sublist("verbose object") =
    verb_list_.sublist("verbose object");

  // cross coupling of PKs
  if (fracture_regions_.size() > 0 && domain == "fracture") {
    out_list.sublist("physical models and assumptions")
      .set<bool>("flow and transport in fractures", true);
  }

  out_list.sublist("verbose object") = verb_list_.sublist("verbose object");
  return out_list;
}


/* ******************************************************************
* Create list of energy BCs.
****************************************************************** */
Teuchos::ParameterList
InputConverterU::TranslateEnergyBCs_(const std::string& domain)
{
  Teuchos::ParameterList out_list;

  MemoryManager mm;

  char* text;
  DOMNodeList* children;
  DOMNode* node;

  // correct list of boundary conditions for given domain
  bool flag;
  if (domain == "fracture")
    node = GetUniqueElementByTagsString_("fracture_network, boundary_conditions", flag);
  else node = GetUniqueElementByTagsString_("boundary_conditions", flag);
  if (!flag) return out_list;

  int ibc(0);
  children = node->getChildNodes();
  int nchildren = children->getLength();

  for (int i = 0; i < nchildren; ++i) {
    DOMNode* inode = children->item(i);
    if (inode->getNodeType() != DOMNode::ELEMENT_NODE) continue;

    // read the assigned regions
    node = GetUniqueElementByTagsString_(inode, "assigned_regions", flag);
    text = mm.transcode(node->getTextContent());
    std::vector<std::string> regions = CharToStrings_(text);

    vv_bc_regions_.insert(vv_bc_regions_.end(), regions.begin(), regions.end());

    node = GetUniqueElementByTagsString_(inode, "thermal_component", flag);
    if (!flag) continue;

    // process a group of similar elements defined by the first element
    // create vectors of values and forms
    auto bcs = ParseCondList_(node, 0.0, 1000.0, "K");

    std::string bcname;
    if (bcs.type == "uniform_temperature") {
      bcs.type = "temperature";
      bcname = "boundary temperature";
    } else if (bcs.type == "outward_energy_flux") {
      bcs.type = "energy flux";
      bcname = "outward energy flux";
    }

    std::stringstream ss;
    ss << "BC " << ibc++;

    // save in the XML files
    Teuchos::ParameterList& tbc_list = out_list.sublist(bcs.type);
    Teuchos::ParameterList& bc = tbc_list.sublist(ss.str());
    bc.set<Teuchos::Array<std::string>>("regions", regions)
      .set<std::string>("spatial distribution method", "none");

    Teuchos::ParameterList& bcfn = bc.sublist(bcname);
    TranslateGenericMath_(bcs, bcfn);
  }

  return out_list;
}

} // namespace AmanziInput
} // namespace Amanzi
