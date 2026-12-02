# Clean-up
* clean-up data structures, put everything in one struct
* work directly in structs directly (are struct operations permanent across function calls?) --> make something like OO approach

# Improvements
* introduce time varying constants
* introduce stagewise constants
* allow for named body indices and references

# New Features
* ocp++ DAE template (`ocp_pp_dae.hpp.tem`, invoked via `makeCAGEM(..., {'_ocp_pp_dae.hpp'})`):
  * end-to-end `ocp::ContinuousProblem` + `ImplicitRkIntegrator` solve on a small pendulum OCP
  * exact `F_hess_prod` (full-z bilinear HVP from maxima) for the Newton/Hessian path
  * optional generation-time parameter defaults file (scalars are zero-init for now)
