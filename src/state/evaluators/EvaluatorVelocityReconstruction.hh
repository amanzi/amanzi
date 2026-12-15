/*
  Copyright 2010-202x held jointly by participating institutions.
  Amanzi is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Ethan Coon
*/

/*!

Computes a cell-centered velocity field, reconstructed from a face-based water
flux by least squares on each cell's faces, using only geometric information.
The water flux is a molar flux integrated over each face, :math:`[mol \, s^{-1}]`.

In the subsurface, this is the Darcy velocity, :math:`[m \, s^{-1}]`:

.. math::

   \mathbf{v} = \frac{\mathbf{q}}{n_l}

where :math:`\mathbf{q}` is the reconstructed flux density and :math:`n_l` is the molar
density of liquid water.

On the surface, the face "area" is a length, so the reconstructed flux is per unit
width, and the velocity, :math:`[m \, s^{-1}]`, also divides by ponded depth:

.. math::

   \mathbf{v} = \left\{ \begin{array}{ll}
      \frac{\mathbf{q}}{n_l \, h} & \qquad h > h_{min} \\
      0 & \qquad h \le h_{min}
   \end{array} \right.

`"evaluator type`" = `"velocity reconstruction`"

.. _evaluator-velocity-reconstruction-spec:
.. admonition:: evaluator-velocity-reconstruction-spec

   * `"is surface`" ``[bool]`` If true, divides by ponded depth.  Defaults to
     true if the domain name contains "surface", false otherwise.

   * `"minimum ponded depth [m]`" ``[double]`` **1.e-5** Only used on the
     surface: below this ponded depth, velocity is set to zero.  The flux
     scales with ponded depth, so the velocity is well defined as depth goes
     to zero, but absolute errors in the flux (e.g. from the nonlinear
     tolerance, or from upwinding at wet/dry fronts) are amplified by 1/h.
     Applications that are sensitive to velocity overshoots in nearly dry
     cells (e.g. erosion in sediment transport) may want a larger value,
     e.g. 1.e-2.

   KEYS:

   - `"water flux`" **DOMAIN-water_flux**
   - `"molar density liquid`" **DOMAIN-molar_density_liquid**
   - `"ponded depth`" **DOMAIN-ponded_depth** Only used on the surface.

   Note that, in the frozen case, the surface flux is computed from the
   unfrozen ponded depth (ponded depth times unfrozen fraction), so velocity
   should divide by the unfrozen ponded depth rather than the total ponded
   depth.  This is not done by default; to do so, set the `"ponded depth
   key`" to a field holding the unfrozen ponded depth (e.g. a multiplicative
   evaluator of ponded depth and unfrozen fraction).

*/

#pragma once

#include "EvaluatorSecondaryMonotype.hh"
#include "Evaluator_Factory.hh"

namespace Amanzi {
class State;

class EvaluatorVelocityReconstruction
  : public EvaluatorSecondaryMonotype<CompositeVector, CompositeVectorSpace> {
 public:
  explicit EvaluatorVelocityReconstruction(Teuchos::ParameterList& plist);
  EvaluatorVelocityReconstruction(const EvaluatorVelocityReconstruction& other) = default;
  virtual Teuchos::RCP<Evaluator> Clone() const override;

 protected:
  // These do the actual work
  virtual void Evaluate_(const State& S, const std::vector<CompositeVector*>& results) override;

  // This should get some careful thought of the right strategy.  Punting for
  // now --etc
  virtual bool IsDifferentiableWRT(const State& S,
                                   const Key& wrt_key,
                                   const Tag& wrt_tag) const override
  {
    return false;
  }

  virtual void UpdateDerivative_(State& S, const Key& wrt_key, const Tag& wrt_tag) override {}

  // This should get some careful thought of the right strategy.  Punting for
  // now --etc
  virtual void EvaluatePartialDerivative_(const State& S,
                                          const Key& wrt_key,
                                          const Tag& wrt_tag,
                                          const std::vector<CompositeVector*>& results) override
  {}

 protected:
  // helper function -- calls Require on all dependencies
  // Called in Basics
  virtual void EnsureCompatibility_ToDeps_(State& S) override;

 protected:
  Key flux_key_;
  Key molar_dens_key_;
  Key depth_key_;
  bool is_surface_;
  double min_depth_;
  Teuchos::RCP<const AmanziMesh::Mesh> mesh_;

 private:
  static Utils::RegisteredFactory<Evaluator, EvaluatorVelocityReconstruction> fac_;
};

} // namespace Amanzi
