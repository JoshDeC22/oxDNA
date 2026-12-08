#ifndef ALIGNMENT_TRAP_H
#define ALIGNMENT_TRAP_H

#include "BaseForce.h"

class AlignmentTrap: public BaseForce {
public:
    LR_vector particle_axis;
    LR_vector simulation_axis;

    AlignmentTrap() : BaseForce() {};
    virtual ~AlignmentTrap() {};

    std::tuple<std::vector<int>, std::string> init(input_file &inp) override;

    LR_vector torque(llint step, LR_vector &pos) override;
    number potential(llint step, LR_vector &pos) override;
};

#endif
