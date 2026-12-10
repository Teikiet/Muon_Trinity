/*
 * (c) Copyright 2026 CORSIKA Project, corsika8@kit.edu
 *
 * This software is distributed under the terms of the 3-clause BSD license.
 * See file LICENSE for a full version of the license.
 */

#pragma once

/**
 * @file DefaultModel.hpp
 *
 * Default SIBYLL version used whenever a template parameter of the SIBYLL
 * classes is omitted (see e.g. corsika::sibyll::Interaction).
 *
 * The SIBYLL classes are templated over the model version, which is a struct
 * with static members that forwards to the Fortran common blocks and
 * subroutines (see modules/sibyll/sibyll2.3d-public.hpp and ...2.3e-public.hpp).
 * Selecting another version is a matter of passing a different pair, e.g.
 *
 * \code
 * corsika::sibyll::Interaction<sibyll23e, sibyll23e_nuclib>
 * \endcode
 */

#include <nuclib23d-public.hpp>
#include <sibyll2.3d-public.hpp>
