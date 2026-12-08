#include "AlignmentTrap.h"
#include "../Particles/BaseParticle.h"

std::tuple<std::vector<int>, std::string> AlignmentTrap::init(input_file &inp) {
    BaseForce::init(inp);

    std::string particles_string;
    getInputString(&inp, "particle", particles_string, 1);

    getInputNumber(&inp, "stiff", &_stiff, 1);

    std::string p_axis_string;
    std::string sim_axis_string;

    getInputString(&inp, "particle_axis", p_axis_string, 1);
    getInputString(&inp, "simulation_axis", sim_axis_string, 1);

    std::vector<number> p_axis = Utils::split_to_numbers(p_axis_string, ",");
    std::vector<number> s_axis = Utils::split_to_numbers(sim_axis_string, ",");

    if (p_axis.size() != 3) {
        throw oxDNAException("Could not parse axis %s in external forces file. Aborting", p_axis_string.c_str());
    }

    if (s_axis.size() != 3) {
        throw oxDNAException("Could not parse axis %s in external forces file. Aborting", sim_axis_string.c_str());
    }

    particle_axis = LR_vector(p_axis[0], p_axis[1], p_axis[2]);
    simulation_axis = LR_vector(s_axis[0], s_axis[1], s_axis[2]);

    particle_axis.normalize();
    simulation_axis.normalize();

    std::vector<int> particle_ids = Utils::get_particles_from_string(CONFIG_INFO->particles(), particles_string, "AlignmentTrap");
    std::string description = Utils::sformat("AlignmentTrap with stiff = %g, particle_axis = %g,%g,%g, simulation_axis = %g,%g,%g", _stiff, particle_axis.x, particle_axis.y, particle_axis.z, simulation_axis.x, simulation_axis.y, simulation_axis.z);

    return std::make_tuple(particle_ids, description);
}

LR_vector AlignmentTrap::torque(llint step, LR_vector &pos) {
    LR_vector axis = _current_particle->orientation * particle_axis;

    return _stiff * axis.cross(simulation_axis);
}

number AlignmentTrap::potential(llint step, LR_vector &pos) {
    LR_vector axis = _current_particle->orientation * particle_axis;

    return -_stiff * (axis * simulation_axis);
}
