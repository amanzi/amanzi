/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Konstantin Lipnikov (lipnikov@lanl.gov)
*/

/*
  Transport PK

*/

#include <algorithm>
#include <limits>
#include <vector>

#include "Epetra_Vector.h"
#include "Epetra_MultiVector.h"
#include "Teuchos_RCP.hpp"

#include "Mesh.hh"
#include "errors.hh"

#include "Transport_PK.hh"

namespace Amanzi {
namespace Transport {

using CV_t = CompositeVector;

/* *******************************************************************
* Calculates extrema of specified solutes and print them.
*
* Constant density: tcc_next is concentration [mol/m^3], flowrate is
*   volumetric [m^3/s], wc = phi*s [-].
* Variable density: tcc_next is mole fraction [mol/mol], flowrate is
*   molar [mol/s], wc = phi*s*n_l [mol/m^3].
* In both cases flowrate*tcc_next is [mol/s] and wc*tcc_next*vol is [mol].
******************************************************************* */
void
Transport_PK::VV_PrintSoluteExtrema(const Epetra_MultiVector& tcc_next,
                                    double dT_MPC,
                                    const std::string& mesh_id)
{
  const auto& flowrate = *S_->Get<CV_t>(flowrate_key_).ViewComponent("face", true);
  const auto& wc = *S_->Get<CV_t>(wc_key_).ViewComponent("cell");

  int num_components = tcc_next.NumVectors();
  std::vector<double> tccmin_vec(num_components), tccmax_vec(num_components);

  tcc_next.MinValue(tccmin_vec.data());
  tcc_next.MaxValue(tccmax_vec.data());

  // variable density: also report concentration C = X * n_l
  std::vector<double> concmin_vec(num_components, 0.0), concmax_vec(num_components, 0.0);
  if (!use_constant_molar_density_) {
    const auto& n_l = *S_->Get<CV_t>(molar_density_liquid_key_).ViewComponent("cell");
    for (int i = 0; i < num_components; i++) {
      concmin_vec[i] = std::numeric_limits<double>::max();
      concmax_vec[i] = std::numeric_limits<double>::lowest();
      for (int c = 0; c < ncells_owned; c++) {
        double conc = tcc_next[i][c] * n_l[0][c];
        concmin_vec[i] = std::min(concmin_vec[i], conc);
        concmax_vec[i] = std::max(concmax_vec[i], conc);
      }
    }
  }

  for (int n = 0; n < runtime_solutes_.size(); n++) {
    int i = FindComponentNumber(runtime_solutes_[n]);
    double tccmin, tccmax;
    tcc_next.Comm().MinAll(&(tccmin_vec[i]), &tccmin, 1); // find the global extrema
    tcc_next.Comm().MaxAll(&(tccmax_vec[i]), &tccmax, 1);

    int nregions = runtime_regions_.size();
    double solute_flux(0.0);
    bool flag(false);

    for (int k = 0; k < nregions; k++) {
      if (mesh_->isValidSetName(runtime_regions_[k], AmanziMesh::FACE)) {
        flag = true;
        auto block = mesh_->getSetEntities(
          runtime_regions_[k], AmanziMesh::FACE, AmanziMesh::Parallel_kind::OWNED);
        int nblock = block.size();

        for (int m = 0; m < nblock; m++) {
          int f = block[m];

          auto cells = mesh_->getFaceCells(f);
          int dir, c = cells[0];

          mesh_->getFaceNormal(f, c, &dir);
          double u = flowrate[0][f] * dir;
          if (u > 0) solute_flux += u * tcc_next[i][c];
        }
      }
    }
    // unit conversion applies only to concentration; mole fractions are dimensionless
    if (use_constant_molar_density_) solute_flux *= units_.concentration_factor();

    double tmp = solute_flux;
    mesh_->getComm()->SumAll(&tmp, &solute_flux, 1);

    if (use_constant_molar_density_) {
      *vo_->os() << runtime_solutes_[n] << mesh_id << ": min=" << units_.OutputConcentration(tccmin)
                 << " max=" << units_.OutputConcentration(tccmax);
    } else {
      double concmin, concmax;
      tcc_next.Comm().MinAll(&(concmin_vec[i]), &concmin, 1);
      tcc_next.Comm().MaxAll(&(concmax_vec[i]), &concmax, 1);

      // n_l is stored in SI units, so C = X * n_l is in mol/m^3 regardless of output units
      *vo_->os() << runtime_solutes_[n] << mesh_id << ": X min=" << tccmin << " max=" << tccmax
                 << " mol/mol, C min=" << concmin << " max=" << concmax << " mol/m^3";
    }
    if (flag) *vo_->os() << ", flux=" << solute_flux << " mol/s";

    // old capability
    mass_solutes_exact_[i] += VV_SoluteVolumeChangePerSecond(i) * dT_MPC;
    double mass_solute(0.0);
    for (int c = 0; c < ncells_owned; c++) {
      double vol = mesh_->getCellVolume(c);
      mass_solute += wc[0][c] * tcc_next[i][c] * vol;
    }
    if (use_constant_molar_density_) mass_solute *= units_.concentration_factor();

    double tmp1 = mass_solute, tmp2 = mass_solutes_exact_[i], mass_exact;
    mesh_->getComm()->SumAll(&tmp1, &mass_solute, 1);
    mesh_->getComm()->SumAll(&tmp2, &mass_exact, 1);

    *vo_->os() << ", total=" << mass_solute << " mol" << std::endl;
  }
}


/* *******************************************************************
* Fancy output of limiter statistics
******************************************************************* */
void
Transport_PK::VV_PrintLimiterStatistics()
{
  if (vo_->getVerbLevel() > Teuchos::VERB_MEDIUM) {
    Teuchos::OSTab tab = vo_->getOSTab();
    for (int n = 0; n < runtime_solutes_.size(); n++) {
      std::string& name = runtime_solutes_[n];

      if (FindComponentNumber(name) == current_component_) {
        const auto limiter = limiter_->limiter();
        if (limiter.get()) {
          double vmin, vavg, vmax;

          limiter->MinValue(&vmin);
          limiter->MaxValue(&vmax);
          limiter->MeanValue(&vavg);

          *vo_->os() << name << ": limiter min/avg/max: " << vmin << " " << vavg << " " << vmax
                     << std::endl;
        }
      }
    }
  }
}


/********************************************************************
* Check completeness of influx boundary conditions.
****************************************************************** */
void
Transport_PK::VV_CheckInfluxBC() const
{
  // advective flux used by transport (volumetric or molar); only its sign matters
  const auto& flowrate = *S_->Get<CV_t>(flowrate_key_).ViewComponent("face", true);

  int number_components = tcc->ViewComponent("cell")->NumVectors();
  std::vector<int> influx_face(nfaces_wghost);

  for (int i = 0; i < number_components; i++) {
    influx_face.assign(nfaces_wghost, 0);

    for (int m = 0; m < bcs_.size(); m++) {
      std::vector<int>& tcc_index = bcs_[m]->tcc_index();
      int ncomp = tcc_index.size();

      for (int k = 0; k < ncomp; k++) {
        if (i == tcc_index[k]) {
          for (auto it = bcs_[m]->begin(); it != bcs_[m]->end(); ++it) {
            int f = it->first;
            influx_face[f] = 1;
          }
        }
      }
    }

    for (int m = 0; m < bcs_.size(); m++) {
      std::vector<int>& tcc_index = bcs_[m]->tcc_index();
      int ncomp = tcc_index.size();

      for (int k = 0; k < ncomp; k++) {
        if (i == tcc_index[k]) {
          for (auto it = bcs_[m]->begin(); it != bcs_[m]->end(); ++it) {
            int f = it->first;
            if (flowrate[0][f] < 0 && influx_face[f] == 0) {
              Errors::Message msg;
              msg << "No influx boundary condition has been found for component " << i << ".\n";
              Exceptions::amanzi_throw(msg);
            }
          }
        }
      }
    }
  }
}


/* *******************************************************************
 * Check that global extrema diminished
 ****************************************************************** */
void
Transport_PK::VV_CheckGEDproperty(Epetra_MultiVector& tracer) const
{
  int i, num_components = tracer.NumVectors();
  std::vector<double> tr_min(num_components), tr_max(num_components);

  tracer.MinValue(tr_min.data());
  tracer.MaxValue(tr_max.data());

  for (i = 0; i < num_components; i++) {
    if (tr_min[i] < 0) {
      std::cout << "Transport_PK: concentration violates GED property" << std::endl;
      std::cout << "    Make an Amanzi ticket or turn off internal transport tests" << std::endl;
      std::cout << "    MyPID = " << MyPID << std::endl;
      std::cout << "    component = " << i << std::endl;
      std::cout << "    time = " << t_physics_ << std::endl;
      std::cout << "    min/max values = " << tr_min[i] << " " << tr_max[i] << std::endl;

      Errors::Message msg;
      msg << "Concentration violates GED property."
          << "\n";
      Exceptions::amanzi_throw(msg);
    }
  }
}


/* ******************************************************************
* Check that the tracer is between 0 and 1.
****************************************************************** */
void
Transport_PK::VV_CheckTracerBounds(Epetra_MultiVector& tracer,
                                   int component,
                                   double lower_bound,
                                   double upper_bound,
                                   double tol) const
{
  Epetra_MultiVector& tcc_prev = *tcc->ViewComponent("cell");

  for (int c = 0; c < ncells_owned; c++) {
    double value = tracer[component][c];
    if (value < lower_bound - tol || value > upper_bound + tol) {
      std::cout << "Transport_PK: tracer violates bounds" << std::endl;
      std::cout << "    Make an Amanzi ticket or turn off internal transport tests" << std::endl;
      std::cout << "    MyPID = " << MyPID << std::endl;
      std::cout << "    component = " << component << std::endl;
      std::cout << "    simulation time = " << t_physics_ << std::endl;
      std::cout << "      cell = " << c << std::endl;
      std::cout << "      center = " << mesh_->getCellCentroid(c) << std::endl;
      std::cout << "      value (old) = " << tcc_prev[component][c] << std::endl;
      std::cout << "      value (new) = " << value << std::endl;

      Errors::Message msg;
      msg << "Tracer violates bounds."
          << "\n";
      Exceptions::amanzi_throw(msg);
    }
  }
}


/* ******************************************************************
* Calculate change of tracer volume per second due to boundary flux.
* This is the simplified version (lipnikov@lanl.gov).
* Variable density: BC values are already converted to mole fractions,
* so the molar flow rate is used and the result is in [mol/s].
****************************************************************** */
double
Transport_PK::VV_SoluteVolumeChangePerSecond(int idx_tracer)
{
  const auto& flowrate = *S_->Get<CV_t>(flowrate_key_).ViewComponent("face", true);

  double volume = 0.0;

  for (int m = 0; m < bcs_.size(); m++) {
    std::vector<int>& tcc_index = bcs_[m]->tcc_index();
    int ncomp = tcc_index.size();

    for (int i = 0; i < ncomp; i++) {
      if (tcc_index[i] == idx_tracer) {
        for (auto it = bcs_[m]->begin(); it != bcs_[m]->end(); ++it) {
          int f = it->first;

          std::vector<double>& values = it->second;

          if (downwind_cells_[f].size() > 0) {
            int c2 = downwind_cells_[f][0];

            if (f < nfaces_owned && c2 >= 0) {
              double u = fabs(flowrate[0][f]);
              volume += u * values[i];
            }
          }
        }
      }
    }
  }
  return volume;
}


/* *******************************************************************
* Error estimate uses analytic function and solution.
* ***************************************************************** */
void
Transport_PK::CalculateLpErrors(AnalyticFunction f,
                                double t,
                                Epetra_Vector* sol,
                                double* L1,
                                double* L2)
{
  int ncells = mesh_->getNumEntities(AmanziMesh::CELL, AmanziMesh::Parallel_kind::OWNED);

  *L1 = *L2 = 0.0;
  for (int c = 0; c < ncells; c++) {
    const AmanziGeometry::Point& xc = mesh_->getCellCentroid(c);
    double d = (*sol)[c] - f(xc, t);

    double volume = mesh_->getCellVolume(c);
    *L1 += fabs(d) * volume;
    *L2 += d * d * volume;
  }

  double tmp_out[2], tmp_in[2] = { *L1, *L2 };
  mesh_->getComm()->SumAll(tmp_in, tmp_out, 2);
  *L1 = tmp_out[0];
  *L2 = sqrt(tmp_out[1]);
}

} // namespace Transport
} // namespace Amanzi
