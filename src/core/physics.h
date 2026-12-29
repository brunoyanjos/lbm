#pragma once
#include <limits>
#include "types.cuh"
#include "geometry.h"
#include "../lbm/stencil_active.cuh"

#ifndef LBM_RE
#define LBM_RE 3200.0
#endif

#ifndef LBM_U_LID
#define LBM_U_LID 0.0256
#endif

constexpr real_t RE = static_cast<real_t>(LBM_RE);
constexpr real_t U_LID = static_cast<real_t>(LBM_U_LID);
static_assert(U_LID > 0 && U_LID <= std::numeric_limits<real_t>::max(),
              "LBM_U_LID must be finite and positive");

constexpr real_t L_CHAR = static_cast<real_t>(NX - 1);

constexpr real_t VISC = U_LID * L_CHAR / RE;
constexpr real_t TAU = static_cast<real_t>(0.5) + Stencil::as2 * VISC;
constexpr real_t OMEGA = static_cast<real_t>(1.0) / TAU;

constexpr real_t RHO_0 = static_cast<real_t>(1.0);
