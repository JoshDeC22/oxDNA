/* 
* MicroBead.h
*
* Created on: 17/nov/2026
*   Author: Joshua DeCoteau
*/

#include "BaseParticle.h"

/*
 * @brief Represents a plastic bead commonly seen in optical tweezers experiments
*/

class MicroBead: public BaseParticle {
protected:
    unsigned int id;

    void add_site(const LR_vector &position, unsigned int target_nucleotide);
public:
    struct InteractionSite {
        LR_vector local_position;
        unsigned int target_nucleotide;
    };

    struct AnchorResult {
        LR_vector anchor;
        bool attachment_exists;
    };

    number radius;
    number anchor_stiffness;

    std::vector<InteractionSite> sites;

    MicroBead(input_file &inp);
    virtual ~MicroBead() = default;

    bool is_rigid_body() const override {
        return true;
    }

    void set_positions() override;

    AnchorResult get_anchor(unsigned int nucleotide_index) const;
};
