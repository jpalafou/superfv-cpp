#include "config.hpp"

#include <cstddef>
#include <fstream>
#include <ios>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

#include "boundary_conditions.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "io.hpp"
#include "mesh.hpp"
#include "muscl.hpp"
#include "ode.hpp"
#include "schemes.hpp"
#include "solver.hpp"

using PassivesVector = std::vector<std::string>;

namespace {
    struct Config {
        // required config members start with invalid values.
        std::string         integrator;
        int                 nx = -1;
        int                 p = -1;
        std::string         ic;
        Real                tstop = -1.0;

        // optional config members and their defaults.
        Real                cfl = 0.8;
        bool                clip_last_dt = true;
        std::string         fallback_cascade = "muscl";
        std::size_t         fprint = 0;
        Real                gamma = 1.4;
        bool                include_corners = true;
        std::size_t         max_steps =  std::numeric_limits<std::size_t>::max();
        std::string         MUSCL_limiter = "moncen";
        bool                NAD = true;
        std::optional<int>  nghost;
        std::size_t         nout = 0;
        std::size_t         nrev = 1;
        std::size_t         ny = 1;
        std::size_t         nz = 1;
        std::string         output_dir = "out";
        bool                overwrite = false;
        Real                P_min = 1e-12;
        bool                PAD = true;
        PassivesVector      passives;
        Real                rho_min = 1e-12;
        std::string         riemann_solver = "hllc";
        std::string         scheme = "fvfb";
        bool                SED = true;
        Real                tolerance = 1e-5;
        std::string         x_lower = "periodic";
        std::string         x_upper = "periodic";
        Real                xlim0 = 0.0;
        Real                xlim1 = 1.0;
        std::string         y_lower = "periodic";
        std::string         y_upper = "periodic";
        Real                ylim0 = 0.0;
        Real                ylim1 = 1.0;
        std::string         z_lower = "periodic";
        std::string         z_upper = "periodic";
        Real                zlim0 = 0.0;
        Real                zlim1 = 1.0;
    };

    SolverParams make_solver_params(const Config& config) {
        Integrator integrator;
        if      (config.integrator == "forward_euler") {integrator = Integrator::forward_euler;}
        else if (config.integrator == "muscl_hancock") {integrator = Integrator::hancock;}
        else if (config.integrator == "rk4") {integrator = Integrator::rk4;}
        else if (config.integrator == "ssprk2") {integrator = Integrator::ssprk2;}
        else if (config.integrator == "ssprk3") {integrator = Integrator::ssprk3;}
        else {throw std::invalid_argument("unknown integrator: " + config.integrator);}

        const auto parse_fallback_cascade = [](const std::string& value) -> FallbackCascade {
            if      (value == "none") {return FallbackCascade::none;}
            else if (value == "full") {return FallbackCascade::full;}
            else if (value == "muscl") {return FallbackCascade::MUSCL;}
            else if (value == "muscl0") {return FallbackCascade::MUSCL0;}
            else {throw std::invalid_argument("unknown fallback cascade: " + value);}
        };

        const auto parse_MUSCL_limiter = [](const std::string& value) -> SlopeLimiter {
            if      (value == "none") {return SlopeLimiter::none;}
            else if (value == "minmod") {return SlopeLimiter::minmod;}
            else if (value == "moncen") {return SlopeLimiter::moncen;}
            else if (value == "pp2d") {return SlopeLimiter::pp2d;}
            else {throw std::invalid_argument("unknown MUSCL limiter: " + value);}
        };

        const auto parse_riemann_solver = [](const std::string& value) -> RiemannSolver {
            if      (value == "llf") {return RiemannSolver::LLF;}
            else if (value == "hllc") {return RiemannSolver::HLLC;}
            else {throw std::invalid_argument("unknown Riemann solver: " + value);}
        };

        const HydroParams hydro{
            .gamma = config.gamma,
            .cfl = config.cfl,
            .rho_min = config.rho_min,
            .P_min = config.P_min,
            .riemann_solver = parse_riemann_solver(config.riemann_solver)
        };
        const UniformMeshParams mesh{
            .xlim0 = config.xlim0,
            .xlim1 = config.xlim1,
            .nx = static_cast<std::size_t>(config.nx),
            .ylim0 = config.ylim0,
            .ylim1 = config.ylim1,
            .ny = config.ny,
            .zlim0 = config.zlim0,
            .zlim1 = config.zlim1,
            .nz = config.nz
        };
        const IOParams io{
            .fprint=config.fprint,
            .nout=config.nout,
            .output_dir=config.output_dir,
            .overwrite=config.overwrite
        };
        const SlopeLimiter limiter = parse_MUSCL_limiter(config.MUSCL_limiter);
        if (limiter == SlopeLimiter::pp2d && mesh.ndim() != 2) {
            throw std::invalid_argument("pp2d requires a 2D mesh.");
        }
        const FallbackCascade cascade = parse_fallback_cascade(config.fallback_cascade);
        const auto parse_scheme = [&](const std::string& value) -> PrimaryScheme {
            if (value == "muscl") {return MUSCL_Scheme{limiter};}
            if (value != "fv" && value != "fvfb") {throw std::invalid_argument("unknown scheme: " + value);}
            if (config.p < 0) {throw std::invalid_argument("fv and fvfb require p >= 0.");}

            const PolyScheme poly{static_cast<std::size_t>(config.p)};
            if (value == "fv") {return poly;}

            return MOOD_Scheme{
                .primary = poly,
                .fallback_schemes = make_fallback_schemes(poly.p, cascade, limiter, config.nrev),
                .nrev = config.nrev,
                .tol = config.tolerance,
                .numerical_admissibility_detection = config.NAD,
                .physical_admissibility_detection = config.PAD,
                .smooth_extrema_detection = config.SED,
                .include_corners = config.include_corners
            };
        };
        const PrimaryScheme scheme = parse_scheme(config.scheme);
        if (integrator == Integrator::hancock && !std::holds_alternative<MUSCL_Scheme>(scheme)) {
            throw std::invalid_argument("muscl_hancock requires scheme=muscl.");
        }
        const BC_Params bc{
            .nghost = config.nghost ? static_cast<std::size_t>(*config.nghost) : compute_nghost(scheme, mesh.ndim()),
            .x_lower = config.x_lower,
            .x_upper = config.x_upper,
            .y_lower = config.y_lower,
            .y_upper = config.y_upper,
            .z_lower = config.z_lower,
            .z_upper = config.z_upper
        };
        return {
            .hydro = hydro,
            .mesh = mesh,
            .bc = bc,
            .io = io,
            .scheme = scheme,
            .integrator = integrator,
            .ic = config.ic,
            .passives = config.passives,
            .tstop = config.tstop,
            .max_steps = config.max_steps,
            .clip_last_dt = config.clip_last_dt
        };
    }

    std::string trim(const std::string& text) {
        const auto first = text.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) {return "";}
        return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
    }
}

SolverParams read_config(const std::string& path) {
    std::ifstream file(path);
    if (!file) {throw std::invalid_argument("cannot open config file: " + path);}

    Config config;
    std::string line;
    std::size_t line_number = 0;
    while (std::getline(file, line)) {
        ++line_number;
        line = trim(line.substr(0, line.find('#')));
        if (line.empty()) {continue;}
        const std::string location = path + ":" + std::to_string(line_number) + ": ";
        const auto equal = line.find('=');
        if (equal == std::string::npos) {throw std::invalid_argument(location + "expected key=value");}
        const std::string key = trim(line.substr(0, equal));
        std::istringstream input(line.substr(equal + 1));
        if      (key == "cfl") {input >> config.cfl;}
        else if (key == "clip_last_dt") {input >> std::boolalpha >> config.clip_last_dt;}
        else if (key == "fallback_cascade") {input >> config.fallback_cascade;}
        else if (key == "fprint") {input >> config.fprint;}
        else if (key == "gamma") {input >> config.gamma;}
        else if (key == "include_corners") {input >> std::boolalpha >> config.include_corners;}
        else if (key == "integrator") {input >> config.integrator;}
        else if (key == "max_steps") {input >> config.max_steps;}
        else if (key == "MUSCL_limiter") {input >> config.MUSCL_limiter;}
        else if (key == "NAD") {input >> std::boolalpha >> config.NAD;}
        else if (key == "nghost") {input >> config.nghost.emplace();}
        else if (key == "nout") {input >> config.nout;}
        else if (key == "nrev") {input >> config.nrev;}
        else if (key == "nx") {input >> config.nx;}
        else if (key == "ny") {input >> config.ny;}
        else if (key == "nz") {input >> config.nz;}
        else if (key == "output_dir") {input >> config.output_dir;}
        else if (key == "overwrite") {input >> std::boolalpha >> config.overwrite;}
        else if (key == "p") {input >> config.p;}
        else if (key == "P_min") {input >> config.P_min;}
        else if (key == "PAD") {input >> std::boolalpha >> config.PAD;}
        else if (key == "passive") {input >> config.passives.emplace_back();}
        else if (key == "rho_min") {input >> config.rho_min;}
        else if (key == "riemann_solver") {input >> config.riemann_solver;}
        else if (key == "scheme") {input >> config.scheme;}
        else if (key == "SED") {input >> std::boolalpha >> config.SED;}
        else if (key == "ic") {input >> config.ic;}
        else if (key == "tolerance") {input >> config.tolerance;}
        else if (key == "tstop") {input >> config.tstop;}
        else if (key == "x_lower") {input >> config.x_lower;}
        else if (key == "x_upper") {input >> config.x_upper;}
        else if (key == "xlim0") {input >> config.xlim0;}
        else if (key == "xlim1") {input >> config.xlim1;}
        else if (key == "y_lower") {input >> config.y_lower;}
        else if (key == "y_upper") {input >> config.y_upper;}
        else if (key == "ylim0") {input >> config.ylim0;}
        else if (key == "ylim1") {input >> config.ylim1;}
        else if (key == "z_lower") {input >> config.z_lower;}
        else if (key == "z_upper") {input >> config.z_upper;}
        else if (key == "zlim0") {input >> config.zlim0;}
        else if (key == "zlim1") {input >> config.zlim1;}
        else {throw std::invalid_argument(location + "unknown config parameter: " + key);}
        char trailing;
        if (!input || (input >> trailing)) {throw std::invalid_argument(location + "invalid value for " + key);}
    }
    if (file.bad()) {throw std::invalid_argument("cannot read config file: " + path);}
    if (config.integrator.empty()) {throw std::invalid_argument(path + ": missing required key: integrator");}
    if (config.nghost && *config.nghost < 1) {throw std::invalid_argument(path + ": nghost must be positive");}
    if (config.nx == -1) {throw std::invalid_argument(path + ": missing required key: nx");}
    if (config.ic.empty()) {throw std::invalid_argument(path + ": missing required key: ic");}
    if (config.tstop == -1.0) {throw std::invalid_argument(path + ": missing required key: tstop");}

    return make_solver_params(config);
}
