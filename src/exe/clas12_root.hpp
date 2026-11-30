
// ---------------------- similar to clas12_yields but for a root output file ----------------------
#ifndef MAIN_H_GUARD
#define MAIN_H_GUARD

#include <iostream>
#include <string>
#include "TFile.h"
#include "TH1.h"
#include "branches.hpp"
#include "colors.hpp"
#include "cuts.hpp"
#include "reaction.hpp"
#include "rootwriter.hpp"
#include <unordered_set>
#include "TLorentzVector.h"
#include <algorithm>

// Helper function to check if a string contains a substring (case-sensitive)
bool contains(const std::string& str, const std::string& substr) {
  return str.find(substr) != std::string::npos;
}

template <class CutType>
size_t run(std::shared_ptr<TChain> _chain, const std::shared_ptr<RootWriter>& _root, int thread_id, const std::string& output_filename) {
  // Get the number of events in this thread
  // size_t num_of_events = (int)_chain->GetEntries();
  // Get the number of events in this thread
  size_t num_of_events = _chain->GetEntries();

  // Determine the beam energy from the environment variable
  float beam_energy = 10.6;
  if (getenv("BEAM_E") != NULL) beam_energy = atof(getenv("BEAM_E"));

  // Determine the data processing type (gen, rec, or exp) based on output filename
  bool is_gen_data = contains(output_filename, "gen");
  bool is_rec_data = contains(output_filename, "rec");
  bool is_exp_data = contains(output_filename, "exp");

  // Diagnostic counter for generated events
  size_t gen_fill_count = 0;

  // Print event count diagnostics
  std::cout << "\n========== EVENT COUNT DIAGNOSTICS ==========\n";
  std::cout << "Thread ID: " << thread_id << "\n";
  std::cout << "Chain entries: " << _chain->GetEntries() << "\n";
  std::cout << "num_of_events: " << num_of_events << "\n";
  std::cout << "Is generated data: " << is_gen_data << "\n";
  std::cout << "=============================================\n";

  // Ensure only one data type is selected
  if ((is_gen_data + is_rec_data + is_exp_data) > 1) {
    throw std::invalid_argument("Output filename must specify exactly one data type: gen, rec, or exp.");
  }

  // Determine the topology based on output filename
  bool is_topology_excl = contains(output_filename, "excl");
  bool is_topology_mProt = contains(output_filename, "mProt");
  bool is_topology_mPip = contains(output_filename, "mPip");
  bool is_topology_mPim = contains(output_filename, "mPim");

  // Ensure only one topology is selected
  if ((is_topology_excl + is_topology_mProt + is_topology_mPip + is_topology_mPim) > 1) {
    throw std::invalid_argument("Output filename must specify exactly one topology: excl, mProt, mPip, or mPim.");
  }

  // Print some information for each thread
  std::cout << "=============== " << MAGENTA << "Thread " << thread_id << DEF << " =============== " << BLUE
            << num_of_events << " Events " << DEF << "===============\n";

  // Make a data object which all the branches can be accessed from
  auto data = (is_gen_data || is_rec_data) 
               ? std::make_shared<Branches12>(_chain, true)  // For gen and rec
               : std::make_shared<Branches12>(_chain);       // For exp

  std::cout << "Branches12 constructed for thread " << thread_id << std::endl;

  static std::atomic<size_t> total_events{0};
  static std::atomic<size_t> total_twopion_events{0};

  // Event-level cut counters (local to this thread)
  size_t events_read = 0;
  size_t rejected_no_mc = 0;
  size_t rejected_electron = 0;
  size_t rejected_missing_particle = 0;
  size_t rejected_topology = 0;
  size_t rejected_wq2_weight = 0;
  size_t events_survived_all_cuts = 0;

  // For each event
  for (size_t current_event = 0; current_event < num_of_events; current_event++) {

    // Get current event
    // _chain->GetEntry(current_event);

    Long64_t bytes_read = _chain->GetEntry(current_event);

    if (current_event < 20) {
        std::cout << "Entry " << current_event
                  << " | bytes read = " << bytes_read
                  << " | event number = " << data->event()
                  << std::endl;
    }

    if (bytes_read <= 0) {
        std::cerr << "Failed to read entry " << current_event << std::endl;
        continue;
    }

    if (!is_gen_data && (is_rec_data || is_exp_data)) {
        events_read++;
    }

    if (current_event < 10) {
        std::cout
            // << "event=" << current_event
            // << " gpart=" << data->gpart()
            // << " mc_npart=" << data->mc_npart()
            // << " run=" << data->run()
            // << " event=" << data->event()

            << "Thread " << thread_id
            << " current_event=" << current_event
            << " data->event()=" << data->event()
            << std::endl;
    }
    
    // If we are the 0th thread print the progress of the thread every 1000 events
    if (thread_id == 0 && current_event % 1000 == 0)
      std::cout << "\t" << (100 * current_event / num_of_events) << " %\r" << std::flush;
      
      // ----- Process Generated Data -----
      if (is_gen_data) {
        csv_data output;

        output.pid_prot_mc = 0;
        output.pid_pip_mc = 0;
        output.pid_pim_mc = 0;
        // ----- Generated reaction class -----
        auto mc_event = std::make_shared<MCReaction>(data, beam_energy, "gen");
        for (int part = 1; part < data->mc_npart(); part++) {
          int mc_pid = data->mc_pid(part);

          if (data->mc_pid(part) == PIP) {
            mc_event->SetMCPip(part);
            output.pid_pip_mc = mc_pid;
          } else if (data->mc_pid(part) == PROTON) {
            mc_event->SetMCProton(part);
            output.pid_prot_mc = mc_pid;
          } else if (data->mc_pid(part) == PIM) {
            mc_event->SetMCPim(part);
            output.pid_pim_mc = mc_pid;
          }
        }

        // ----- Generated data output -----
        // output.event = current_event;
        output.mc_run = data->mc_run();
        output.mc_event = data->mc_event();
        output.w_mc = mc_event->W_mc();
        output.q2_mc = mc_event->Q2_mc();
        output.weight_gen = mc_event->weight();

        // static std::atomic<size_t> gen_fill_count{0};
        // gen_fill_count.fetch_add(1, std::memory_order_relaxed);

        _root->Fill(output);
        ++gen_fill_count;
        total_events.fetch_add(1, std::memory_order_relaxed);
      }

      // ----- Process Reconstructed Data -----
      else if (is_rec_data || is_exp_data) {
        int statusPim = -9999;
        int statusPip = -9999;
        int statusProt = -9999;
        float vertex_hadron[3][3];

        csv_data output;

        output.pid_prot_rec = 0;
        output.pid_pip_rec = 0;
        output.pid_pim_rec = 0;

        output.pid_prot_mc = 0;
        output.pid_pip_mc = 0;
        output.pid_pim_mc = 0;

        // Make cuts
        // if (is_rec_data && data->mc_npart() < 1) continue;

        // Reject reconstructed events with no MC particles
        if (is_rec_data && data->mc_npart() < 1) {
            rejected_no_mc++;
            continue;
        }
        auto dt = std::make_shared<Delta_T>(data);
        auto cuts = std::make_shared<Pass2_Cuts>(data);

        if (current_event == 0) {
            std::cout << "ElectronCuts first event = " << cuts->ElectronCuts()  << std::endl;
        }
        
        // if (!cuts->ElectronCuts()) continue;
        
        // total_events.fetch_add(1, std::memory_order_relaxed);
        if (!cuts->ElectronCuts()) {
            rejected_electron++;
            continue;
        }

        total_events.fetch_add(1, std::memory_order_relaxed);

        // ----- Reconstructed reaction class -----
        auto event = std::make_shared<Reaction>(data, beam_energy, is_rec_data ? "rec" : "exp");

        event->SetMissingTopologyMode(!is_topology_excl);

        std::vector<std::pair<int,double>> proton_score;
        std::vector<std::pair<int,double>> pip_score;
        std::vector<std::pair<int,double>> pim_score;

        for (int part = 1; part < data->gpart(); part++) {
            dt->dt_calc(part);

            double p2 =
                data->px(part)*data->px(part) +
                data->py(part)*data->py(part) +
                data->pz(part)*data->pz(part);

            if (cuts->IsProton(part)) {
                proton_score.emplace_back(part, p2);
            }

            else if (cuts->IsPip(part)) {
                pip_score.emplace_back(part, p2);
            }

            else if (cuts->IsPim(part)) {
                pim_score.emplace_back(part, p2);
            }
        }

        int prot_idx = -1;
        int pip_idx  = -1;
        int pim_idx  = -1;

        auto best = [&](auto &vec) {
            if (vec.empty()) return -1;

            return std::max_element(vec.begin(), vec.end(),
                [](auto &a, auto &b) {
                    return a.second < b.second;
                }
            )->first;
        };

        prot_idx = best(proton_score);
        pip_idx  = best(pip_score);
        pim_idx  = best(pim_score);

        // Check whether the event has the particles required by its topology
        bool requires_proton =
            is_topology_excl || is_topology_mPip || is_topology_mPim;

        bool requires_pip =
            is_topology_excl || is_topology_mProt || is_topology_mPim;

        bool requires_pim =
            is_topology_excl || is_topology_mProt || is_topology_mPip;

        if ((requires_proton && prot_idx < 0) ||
            (requires_pip && pip_idx < 0) ||
            (requires_pim && pim_idx < 0)) {

            rejected_missing_particle++;
            continue;
        }

        if (prot_idx >= 0) event->SetProton(prot_idx);
        if (pip_idx  >= 0) event->SetPip(pip_idx);
        if (pim_idx  >= 0) event->SetPim(pim_idx);

        // auto get_mc_pid = [&](int rec_index) {
        //     if (rec_index < 0) return -999;
        //     int mc_idx = data->rectoGen_mcindex(rec_index);
            
        //     if (mc_idx >= 0 && mc_idx < data->mc_npart()) {
        //         return data->mc_pid(mc_idx);
        //     }

        //     return -999;
        // };

        // if (prot_idx >= 0) {
        //     output.pid_prot_rec = data->pid(prot_idx);
        //     output.pid_prot_mc  = get_mc_pid(prot_idx);
        // }

        // if (pip_idx >= 0) {
        //     output.pid_pip_rec = data->pid(pip_idx);
        //     output.pid_pip_mc  = get_mc_pid(pip_idx);
        // }

        // if (pim_idx >= 0) {
        //     output.pid_pim_rec = data->pid(pim_idx);
        //     output.pid_pim_mc  = get_mc_pid(pim_idx);
        // }

        // Only retrieve MC particle information for reconstructed simulation.
        if (is_rec_data) {

            auto get_mc_pid = [&](int rec_index) {
                if (rec_index < 0) return -999;

                int mc_idx = data->rectoGen_mcindex(rec_index);

                if (mc_idx >= 0 && mc_idx < data->mc_npart()) {
                    return data->mc_pid(mc_idx);
                }

                return -999;
            };

            if (prot_idx >= 0) {
                output.pid_prot_rec = data->pid(prot_idx);
                output.pid_prot_mc = get_mc_pid(prot_idx);
            }

            if (pip_idx >= 0) {
                output.pid_pip_rec = data->pid(pip_idx);
                output.pid_pip_mc = get_mc_pid(pip_idx);
            }

            if (pim_idx >= 0) {
                output.pid_pim_rec = data->pid(pim_idx);
                output.pid_pim_mc = get_mc_pid(pim_idx);
            }
        }

        // Experimental data: store reconstructed PID only.
        else if (is_exp_data) {

            if (prot_idx >= 0)
                output.pid_prot_rec = data->pid(prot_idx);

            if (pip_idx >= 0)
                output.pid_pip_rec = data->pid(pip_idx);

            if (pim_idx >= 0)
                output.pid_pim_rec = data->pid(pim_idx);
        }
              
        double q2_min_analysis = -1.0, q2_max_analysis = 30.0;
        double w_min_analysis = 1.0, w_max_analysis = 2.5;

        // Dynamically set W and Q2 limits based on BEAM_E
        if (getenv("BEAM_E") != NULL) {
          double beam_energy = atof(getenv("BEAM_E"));
          if (beam_energy < 3) {
            q2_max_analysis = 1.0;
            w_max_analysis = 3.5;
            w_min_analysis = 0.9;
          } else if (beam_energy < 11) {
            q2_min_analysis = 0.0;
            q2_max_analysis = 12.0;
            w_min_analysis = 1.0;
            w_max_analysis = 2.5;
          } else if (beam_energy < 24) {
            q2_min_analysis = 2.0;
            q2_max_analysis = 30.0;
            w_min_analysis = 1.0;
            w_max_analysis = 2.5;
          }
        }

        // Update the condition to use the dynamically set limits
        bool pass_topology =
            (is_topology_excl && event->TwoPion_exclusive()) ||
            (is_topology_mProt && event->TwoPion_missingProt()) ||
            (is_topology_mPip && event->TwoPion_missingPip()) ||
            (is_topology_mPim && event->TwoPion_missingPim());

        if (!pass_topology) {
            rejected_topology++;
            continue;
        }
          // if (event->W() > w_min_analysis && event->W() < w_max_analysis && 
          //     event->Q2() > q2_min_analysis && event->Q2() < q2_max_analysis && 
          //     event->weight() > 0.0) {

          bool pass_wq2_weight =
              event->W() > w_min_analysis &&
              event->W() < w_max_analysis &&
              event->Q2() > q2_min_analysis &&
              event->Q2() < q2_max_analysis &&
              event->weight() > 0.0;

          if (!pass_wq2_weight) {
              rejected_wq2_weight++;
              continue;
          }

          events_survived_all_cuts++;
            // total_twopion_events++;
            total_twopion_events.fetch_add(1, std::memory_order_relaxed);

            // ----- Reconstructed data output -----
            // output.event = current_event;
            // output.run = data->run();
            output.event = data->event();
            output.w = event->W();
            output.q2 = event->Q2();
            output.weight_rec = event->weight(); // * 1e4;

            output.mm2_mPim = event->MM2_mPim();
            output.mm2_mPip = event->MM2_mPip();
            output.mm2_mProt = event->MM2_mProt();
            output.mm2_exclusive = event->MM2_exclusive();

            output.pim_mom_miss = event->pim_momentum();
            output.pim_mom_meas = event->pim_momentum_measured();
            output.pip_mom_miss = event->pip_momentum();
            output.pip_mom_meas = event->pip_momentum_measured();
            output.prot_mom_miss = event->prot_momentum();
            output.prot_mom_meas = event->prot_momentum_measured();
            output.excl_mom = event->Mom_excl();

            output.pim_theta_miss = event->pim_theta_lab();
            output.pim_theta_meas = event->pim_theta_lab_measured();
            output.pip_theta_miss = event->pip_theta_lab();
            output.pip_theta_meas = event->pip_theta_lab_measured();
            output.prot_theta_miss = event->prot_theta_lab();
            output.prot_theta_meas = event->prot_theta_lab_measured();

            output.prot_theta_angle_btwn_P = event->prot_theta_angle_btwn_P();
            output.pip_theta_angle_btwn_P = event->pip_theta_angle_btwn_P();
            output.pim_theta_angle_btwn_P = event->pim_theta_angle_btwn_P();

           _root->Fill(output);
          // }
        }
      // }
    }

    // std::cout << "Percent = " << 100.0 * total_events.load() / num_of_events << std::endl;
    // std::cout << " total no of processed events = " << total_events.load() << std::endl;
    // std::cout << " total no of twopion events = " << total_twopion_events.load() << std::endl;

    // return num_of_events;

    // ============================================================
    // EVENT-LEVEL CUT SUMMARY
    // ============================================================

    if (is_rec_data || is_exp_data) {

        size_t accounted_events =
            rejected_no_mc +
            rejected_electron +
            rejected_missing_particle +
            rejected_topology +
            rejected_wq2_weight +
            events_survived_all_cuts;

        std::cout << "\n\n";
        std::cout << "========== EVENT CUT SUMMARY ==========\n";

        std::cout << "Thread ID:                    "
                  << thread_id << "\n";

        std::cout << "Events read:                  "
                  << events_read << "\n";

        std::cout << "Rejected: no MC particles:    "
                  << rejected_no_mc << "\n";

        std::cout << "Rejected: electron cuts:      "
                  << rejected_electron << "\n";

        std::cout << "Rejected: missing particle:   "
                  << rejected_missing_particle << "\n";

        std::cout << "Rejected: topology:           "
                  << rejected_topology << "\n";

        std::cout << "Rejected: W/Q2/weight:        "
                  << rejected_wq2_weight << "\n";

        std::cout << "Survived all cuts:            "
                  << events_survived_all_cuts << "\n";

        std::cout << "---------------------------------------\n";

        std::cout << "Events accounted for:         "
                  << accounted_events << "\n";

        std::cout << "Events not accounted for:     "
                  << static_cast<long long>(events_read) -
                    static_cast<long long>(accounted_events) << "\n";

        std::cout << "=======================================\n\n";
    }

    // Print final event counts
    std::cout << "\n========== FINAL EVENT COUNTS ==========\n";
    std::cout << "Thread ID: " << thread_id << std::endl;
    std::cout << "Total chain entries: " << num_of_events << std::endl;
    std::cout << "Total no. of processed events: "
              << total_events.load() << std::endl;
    std::cout << "Total no. of twopion events: "
              << total_twopion_events.load() << std::endl;
    std::cout << "Generated fill count: "
              << gen_fill_count << std::endl;
    std::cout << "========================================\n";

    if (num_of_events > 0) {
        std::cout << "Percent processed = "
                  << 100.0 * total_events.load() / num_of_events
                  << "%" << std::endl;
    }

    return num_of_events;
  }

#endif