/*
 * MicroBead.cpp
 *
 * Created on: 17/nov/2026
 *  Author: Joshua DeCoteau
 */

#include "MicroBead.h"
#include "../Utilities/Utils.h"
#include "../Utilities/oxDNAException.h"

void MicroBead::add_site(const LR_vector &position, unsigned int target_nucleotide) { LR_vector local_position = orientationT * (position - pos);

    // Check whether the tether site lies on the surface of the micro bead.
    if (local_position.module() - radius < 0 ) {
        throw oxDNAException("Error in micro bead %zu: the given tether position (%f, %f, %f) is inside the microbead.", id, position.x, position.y, position.z);
    }

    InteractionSite site = { local_position, target_nucleotide };

    sites.emplace_back(site);
}

MicroBead::MicroBead(input_file &inp) : BaseParticle() {
    getInputNumber(&inp, "radius", &radius, 1);
    getInputNumber(&inp, "anchor_stiffness", &anchor_stiffness, 1);

    getInputUInt(&inp, "id", &id, 1);

    std::string particles_str;
    getInputString(&inp, "particle", particles_str, 1);

    std::vector<unsigned int> particles = Utils::split_to_uint(particles_str, ",");

    std::string anchor_str;
    getInputString(&inp, "anchor_positions", anchor_str, 1);

    anchor_str.erase(
        std::remove_if(anchor_str.begin(), anchor_str.end(), [](unsigned char c) {
            return std::isspace(c) || c == '(' || c == ')';
        }),
        anchor_str.end()
    );

    std::vector<number> anchors = Utils::split_to_numbers(anchor_str, ",");

    if (anchors.size() % 3 != 0) {
        throw oxDNAException("Error in micro bead %zu: the anchor positions should all have 3 values.", id);
    }

    if (particles.size() != anchors.size() / 3) {
        throw oxDNAException("Error in micro bead %zu: found a different number of anchors and anchored particles. Found %zu anchored particles and %zu anchors.", id, particles.size(), anchors.size() / 3);
    }

    size_t ind = 0;
    for (unsigned int particle : particles) {
        LR_vector anchor_position = LR_vector(anchors[ind], anchors[ind + 1], anchors[ind + 2]);
        add_site(anchor_position, particle);

        ind += 3;
    }

    int_centers.resize(sites.size());
}

void MicroBead::set_positions() {
    for (size_t i = 0; i < sites.size(); i++) {
        int_centers[i] = orientation * sites[i].local_position;
    }
}

MicroBead::AnchorResult MicroBead::get_anchor(unsigned int nucleotide_index) const {
    bool attachment_exists = false;
    LR_vector anchor;

    for (size_t i = 0; i < int_centers.size(); i++) {
        if (nucleotide_index == sites[i].target_nucleotide) {
            attachment_exists = true;
            anchor = int_centers[i] + pos;
        }
    }

    return MicroBead::AnchorResult { anchor, attachment_exists };
}
