#pragma once

#include <string_view>

#include "hydro.hpp"
#include "utils.hpp"

using InitialCondition = Primitives (*)(const xyzCoord&);
using        PassiveIC =       Real (*)(const xyzCoord&);

InitialCondition get_initial_condition(std::string_view name);
       PassiveIC        get_passive_ic(std::string_view name);
