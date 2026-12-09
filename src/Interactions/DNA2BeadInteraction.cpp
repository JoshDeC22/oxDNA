#include "DNA2BeadInteraction.h"
#include "BaseInteraction.h"
#include "DNA2Interaction.h"
#include "../Utilities/TopologyParser.h"
#include "../Utilities/oxDNAException.h"
#include "../Utilities/Utils.h"
#include "../Particles/DNANucleotide.h"

#include <fstream>
#include <sstream>

std::vector<input_file> DNA2BeadInteraction::get_beadblocks() {
    std::vector<input_file> bead_blocks;

    if (!include_beads) {
        return bead_blocks;
    }

    std::ifstream beads(bead_file.c_str());
    if (!beads.good()) {
        throw oxDNAException("Can't read bead file '%s'", bead_file.c_str());
    }

    OX_LOG(Logger::LOG_INFO, "Parsing bead file %s", bead_file.c_str());

    int open = 0;
    int justopen = 0;
    int a = beads.get();

    bool is_commented = false;
    std::stringstream bead_str;

    while (beads.good()) {
        justopen = 0;

        switch (a) {
            case '#':
                is_commented = true;
                break;
            case '\n':
                is_commented = false;
                break;
            case '{':
                if (!is_commented) {
                    open++;
                    justopen = 1;
                }
                break;
            case '}':
                if (!is_commented) {
                    if (justopen) throw oxDNAException("Syntax error in '%s': nothing between parentheses", bead_file.c_str());
                    open--;
                }
                break;
            default:
                break;
        }

        if (!is_commented) bead_str << (char) a;
        if (open > 1 || open < 0) throw oxDNAException("Syntax error in '%s': parentheses do not match", bead_file.c_str());
        a = beads.get();
    }

    bead_str.clear();
    bead_str.seekg(0, std::ios::beg);
    a = beads.get();

    while (bead_str.good()) {
        while (a != '{' && bead_str.good()) {
            a = bead_str.get();
        }
        if (!bead_str.good()) {
            break;
        }

        a = bead_str.get();
        std::string input_string("");

        while (a != '}' && bead_str.good()) {
            input_string += a;
            a = bead_str.get();
        }

        input_file inp;
        inp.init_from_string(input_string);

        bead_blocks.emplace_back(inp);
    }

    return bead_blocks;
}

number DNA2BeadInteraction::shifted_wca(const LR_vector &displacement, LR_vector &force, number distance, bool update_forces) {
    const number r = displacement.module();

    if (r >= distance) {
        return 0.0;
    }

    const number s = r - distance + S_MULTIPLIER * sigma;

    if (s <= 0.0 || r <= 0.0) {
        throw oxDNAException("Invalid bead-particle overlap");
    }

    const number x = sigma / s;
    const number x2 = x * x;
    const number x6 = x2 * x2 * x2;

    const number energy = 4.0 * epsilon * (x6 * x6 - x6 + 0.25);

    if (update_forces) {
        force = displacement * (24.0 * epsilon * x6 * (2.0 * x6 - 1.0) / (s * r));
    }

    return energy;
}

number DNA2BeadInteraction::dna_bead_interactions(MicroBead *p, BaseParticle *q, const LR_vector &r, bool update_forces) {
    const MicroBead::AnchorResult result = p->get_anchor(q->index);

    number energy = 0.0;

    // Tethers
    if (result.attachment_exists) {
        const LR_vector dr = _box->min_image(q->pos, result.anchor);

        energy += 0.5 * p->anchor_stiffness * dr.norm();

        if (update_forces) {
            LR_vector F = dr * p->anchor_stiffness;
            q->force += F;
            p->force -= F;

            const LR_vector lever = result.anchor - p->pos;
            const LR_vector torque_global = lever.cross(-F);

            p->torque += p->orientationT * torque_global;
        }
    }

    // Excluded volume
    const number exclusion_distance = (q->type == BEAD) ? p->radius + static_cast<MicroBead*>(q)->radius : p->radius;

    LR_vector F;
    energy += shifted_wca(r, F, exclusion_distance, update_forces);

    if (update_forces) {
        q->force += F;
        p->force -= F;
    }

    return energy;
}

void DNA2BeadInteraction::get_settings(input_file &inp) {
    DNA2Interaction::get_settings(inp);

    getInputBool(&inp, "beads", &include_beads, 0);

    if (include_beads) {
        getInputString(&inp, "bead_file", bead_file, 1);
    }

    sigma = 0.3;
    getInputNumber(&inp, "EV_length_scale", &sigma, 0);

    epsilon = 2.0;
    getInputNumber(&inp, "EV_energy_scale", &epsilon, 0);

    const number stiffness = 72.0 * epsilon / (std::cbrt(2.0) * sigma * sigma);
    OX_LOG(Logger::LOG_INFO, "Microbead excluded volume stiffness: %.6f", stiffness);
}

void DNA2BeadInteraction::init() {
    DNA2Interaction::init();
}

void DNA2BeadInteraction::read_topology(int *N_strands, std::vector<BaseParticle *> &particles) {
    BaseInteraction::read_topology(N_strands, particles);

    TopologyParser parser(_topology_filename);

    int N_from_topology = 0;

    if (parser.is_new_topology()) {
        parser.parse_new_topology();

        int strand_n = 0;
        int current_ind = 0;

        for (input_file &seq_input : parser.lines()) {
            bool is_circular = false;
            getInputBool(&seq_input, "circular", &is_circular, 0);

            std::string type;
            std::string seq;

            getInputString(&seq_input, "specs", seq, 1);

            if (getInputString(&seq_input, "type", type, 0) == KEY_FOUND) {
                if (type != "DNA" && type != "BEAD") {
                    throw oxDNAException("topology file, strand %d (line %d): the DNA2Bead interaction only supports type=DNA or type=BEAD strands.", strand_n, strand_n + 1);
                }
            }

            std::vector<int> btypes;
            try {
                btypes = Utils::btypes_from_bead_seq(seq);
            }
            catch (oxDNAException &e) {
                throw oxDNAException("topology file, strand %d (line %d): %s", strand_n, strand_n + 1, e.what());
            }

            int N_in_strand = btypes.size();
            if (current_ind + N_in_strand > parser.N()) {
                throw oxDNAException("Too many particles found in the topology file (should be %d), aborting", parser.N());
            }

            for (int i = 0; i < N_in_strand; i++, current_ind++) {
                BaseParticle *p = particles[current_ind];

                p->strand_id = strand_n;
                p->btype = btypes[i];
                p->n3 = P_VIRTUAL;
                p->n5 = P_VIRTUAL;

                if (type == "DNA") {
                    p->type = (p->btype < 0) ? 3 - ((3 - p->btype) % 4) : p->btype % 4;

                    if (i > 0) {
                        p->n5 = particles[current_ind - 1];
                        p->affected.push_back(ParticlePair(p->n5, p));
                    }
                    if (i < N_in_strand - 1) {
                        p->n3 = particles[current_ind + 1];
                        p->affected.push_back(ParticlePair(p->n3, p));
                    }
                    else if (is_circular) {
                        BaseParticle *first = particles[current_ind - i];
                        p->n3 = first;
                        p->affected.push_back(ParticlePair(first, p));
                        first->n5 = p;
                        first->affected.push_back(ParticlePair(p, first));
                    }
                }
                else {
                    p->type = BEAD;
                }
            }

            strand_n++;
        }
        N_from_topology = current_ind;
    }
    else {
        N_from_topology = parser.parse_old_bead_topology(particles);
    }

    if (N_from_topology != (int) particles.size()) {
        throw oxDNAException("The number of particles specified in the header of the topology file (%d) and the number of particles found in the topology file (%d) don't match. Aborting.", N_from_topology, particles.size());
    }

    *N_strands = parser.N_strands();
}

void DNA2BeadInteraction::allocate_particles(std::vector<BaseParticle *> &particles) {
    std::vector<input_file> bead_blocks = get_beadblocks();

    for (size_t i = 0; i < particles.size() - bead_blocks.size(); i++) {
        particles[i] = new DNANucleotide(_grooving);
    }

    size_t ind = 0;
    for (size_t i = particles.size() - bead_blocks.size(); i < particles.size(); i++, ind++) {
        input_file bead_block = bead_blocks[ind];
        particles[i] = new MicroBead(bead_block);
    }
}

number DNA2BeadInteraction::pair_interaction_nonbonded(BaseParticle *p, BaseParticle *q, bool compute_r, bool update_forces) {
    if (compute_r) {
        _computed_r = _box->min_image(p->pos, q->pos);
    }

    if (p->type == BEAD) {
        return dna_bead_interactions(static_cast<MicroBead*>(p), q, _computed_r, update_forces);
    }
    else if (q->type == BEAD) {
        return dna_bead_interactions(static_cast<MicroBead*>(q), p, -_computed_r, update_forces);
    }

    return DNA2Interaction::pair_interaction_nonbonded(p, q, false, update_forces); // Don't compute r twice
}
