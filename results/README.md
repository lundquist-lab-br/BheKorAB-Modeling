# Derived tables

Output of the analysis and screening scripts. These are the numbers the figures
and the manuscript text are built from, so a figure can be redrawn without the
trajectories or the prediction ensembles.

- `md/` comes from `../analysis/trajectory/`, one table per observable, with a
  few `.npz` and `.npy` intermediates that the figure scripts load directly.
- `prediction/` comes from `../prediction/screening/` and `../prediction/selection/`,
  one row per predicted model.

Two cautions. First, the MD tables correspond to the final analysis window (160
ns for the tetramer arms, 140 ns for the DS1 dimer, 150 ns for the KorA dimer);
rerun `an_tet.py` or `an_ds1.py` after extending a trajectory rather than mixing
windows. Second, `pooled21.npz` is older than the workspace copy that produced
the embedded Figure C, so a figure rebuilt from it reproduces the time-series
column exactly but differs in the heatmap panels, in which cells carry the
start-of-production outline. Regenerate it with `an_tet.py` before treating a
rebuilt Figure C as equivalent.

Column names are listed below so a table can be found without opening it.

## md/

| File | Size | Columns |
|---|---|---|
| `apo_vs_holo_buckle.csv` | 8 rows x 8 cols | run, chain, ds1_edge_mean_A, ds1_edge_max_A, ds1_edge_frames_broken, bend_mean_deg ... |
| `cleft_width_md.csv` | 667 rows x 6 cols | replica, ds1_pair, ds1_contacts_f0, t_ns, linker_gap_A, ds1_height_above_DNA_A |
| `dna_bend_md.csv` | 335 rows x 3 cols | replica, t_ns, straightness |
| `ds1_collapse_firstpassage.csv` | 24 rows x 5 cols | replica, protomer, frac_collapsed, dist_at_10ns, first_collapse_ns |
| `ds1_collapse_md.csv` | 5324 rows x 6 cols | arch, rep, protomer, t_ns, ds1core_dna_min, dbd_dna_min |
| `ds1_contacts_md.csv` | 42 rows x 7 cols | resB, resnB, resC, resnC, occ, mean_min_d ... |
| `ds1_hbond21.npz` | binary | array intermediate |
| `hbond21.npz` | binary | array intermediate |
| `interface_rmsd.csv` | 7032 rows x 6 cols | label, t_ns, irmsd, n_res, system, campaign |
| `interface_rmsd_ref10ns.csv` | 7032 rows x 6 cols | label, t_ns, irmsd, n_res, system, campaign |
| `kink_direction.csv` | 483 rows x 7 cols | source, crossing_deg, antiparallel, bow_A, dot_A, bow_B ... |
| `kink_in_md.csv` | 1842 rows x 5 cols | run, frame, seg, kink_deg, kink_at |
| `kora_asp60_ion_occupancy.csv` | 2328 rows x 6 cols | replica, chain, resid, ion, cutoff_A, occupancy |
| `kora_asp60_site_summary.csv` | 3 rows x 8 cols | replica, n_frames, window_ns, oo_mean, oo_min, oo_max ... |
| `kora_asp60_timeseries.csv` | 701 rows x 5 cols | replica, t_ns, asp60_oo, lys62_bridge, nearest_K_to_asp60 |
| `kora_conformational_change.csv` | 194 rows x 3 cols | chain_pair, resid, dev_A |
| `kora_dimer_dna_observables.csv` | 900 rows x 11 cols | rep, t_ns, dimer_n4, dnaA_n4, baseA_n4, A_52_base_min ... |
| `kora_dimer_interface.csv` | 30 rows x 2 cols | pair, occupancy |
| `kora_dna_basepair_occupancy.csv` | 60 rows x 6 cols | replica, bp, pair, occ_all, occ_first5ns, occ_last5ns |
| `kora_dna_ion_profile.csv` | 20 rows x 4 cols | bp, base_pair, readout_contact, K_minor_groove |
| `kora_dna_readout_footprint.csv` | 20 rows x 6 cols | Unnamed: 0, rep1_anyprot, rep2_anyprot, rep3_anyprot, mean_readout_face, mean_anyprot |
| `kora_interface_timeseries.csv` | 354 rows x 9 cols | replica, t_ns, dimer_contacts, dna_contacts_A, dna_contacts_B, readout_contacts ... |
| `kora_rmsd.csv` | 294 rows x 7 cols | replica, t_ns, dimer_CA, core_19_80, protomerA, protomerB ... |
| `korab_quad_observables.csv` | 983 rows x 17 cols | system, t_ns, box, hookA_dna_min, korbA_dna_min, korbA_dna_n4 ... |
| `korb_arg68_footprint.csv` | 960 rows x 5 cols | replica, protomer, bp, arg68_occupancy_4.5A, after_10ns |
| `korb_arg68_footprint_centres.csv` | 4 rows x 5 cols | replica, c1, c2, c3, c4 |
| `korb_buckle_angles.csv` | 12 rows x 6 cols | system, protomer, mean, sd, p95, max |
| `korb_buckle_summary.csv` | 24 rows x 6 cols | replica, protomer, frac_frames_hbond_broken, mean_bend_deg, sd_bend_deg, max_bend_deg |
| `korb_buckle_timeseries.csv` | 7680 rows x 4 cols | replica, protomer, t_ns, bend_deg |
| `korb_core_pair_distances.csv` | 30976 rows x 6 cols | replica, interface, pair, t_ns, min_dist_A, sym_copy |
| `korb_dbd_orientation.csv` | 720 rows x 7 cols | arch, rep, seg, t, angle, dist ... |
| `korb_dbd_roll.csv` | 720 rows x 10 cols | arch, rep, seg, t, roll, hinge ... |
| `korb_ds1_bend_summary.csv` | 16 rows x 5 cols | run, protomer, frac_hbond_broken, mean_bend_deg, max_bend_deg |
| `korb_ds1_bend_timeseries.csv` | 11206 rows x 4 cols | run, t_ns, protomer, bend_deg |
| `korb_ds1_ion_concentration.csv` | 20 rows x 8 cols | run, ion, n_total, mean_n_in_shell, shell_volume_A3, box_volume_A3 ... |
| `korb_ds1_ion_occupancy.csv` | 7120 rows x 6 cols | run, protomer, ion, cutoff_A, resid, occupancy |
| `korb_ds2_crossing.csv` | 1050 rows x 4 cols | replica, interface, t_ns, crossing_deg |
| `korb_ds2_rearrangement_timeseries.csv` | 782 rows x 11 cols | replica, interface, t_ns, helix_end_pairs_frac, centre_pairs_frac, I32_H39_swap_frac ... |
| `korb_helix_hbonds.csv` | 528 rows x 11 cols | run, chain, hbond, i, in_real_helix, i_interface ... |
| `korb_interface_bsa.csv` | 18 rows x 8 cols | architecture, replica, interface, n_frames, pairs_above_90, bsa_mean ... |
| `korb_interface_contact_counts.csv` | 5400 rows x 6 cols | arch, rep, iface, t, npairs, frac_ref80 |
| `korb_interface_occupancy.csv` | 486 rows x 7 cols | system, interface, pair, chain, resid, occupancy ... |
| `korb_interface_pair_occupancy.csv` | 426 rows x 12 cols | system, interface, res_first, res_second, resid_first, resid_second ... |
| `korb_interface_retention.csv` | 5772 rows x 4 cols | replica, interface, t_ns, frac_start_contacts |
| `korb_interface_retention_summary.csv` | 6 rows x 4 cols | replica, DS1 B-C, DS2 A-B, DS2 C-D |
| `korb_interface_symmetry.csv` | 48 rows x 4 cols | replica, interface, pair, contact |
| `korb_ion_screening_profile.csv` | 100 rows x 8 cols | system, r, K, Cl, prot_pos, prot_neg ... |
| `korb_md_summary.csv` | 20 rows x 19 cols | run, window, n_frames, protomer, R68_occ, R68_mean_A ... |
| `korb_oligo_domain_dna_contacts.csv` | 8 rows x 5 cols | system, protomer, position, mean_contacts, sd |
| `korb_per_residue_ion_probability.csv` | 445 rows x 5 cols | run, ion, resid, res, P |
| `korb_rgr_occupancy.csv` | 24 rows x 5 cols | replica, protomer, arg68_occ_3.5A, arg66_occ_3.5A, n_frames_after10ns |
| `korb_rgr_stability.csv` | 24 rows x 6 cols | system, protomer, res, mean, sd, frac_below_3_5 |
| `korb_rgr_timeseries.csv` | 7696 rows x 5 cols | replica, t_ns, protomer, arg68_A, arg66_A |
| `pion.npy` | binary | array intermediate |
| `pka_equilibrated_his.csv` | 80 rows x 5 cols | frame_ns, group, resid, chain, pKa |
| `pooled21.npz` | binary | array intermediate |
| `pooled23.npz` | binary | array intermediate |

## prediction/

| File | Size | Columns |
|---|---|---|
| `af3_cleft.csv` | 50 rows x 19 cols | job, model, n_kora, n_korb, dna_nt, korB_ifaces ... |
| `af3_korb_iface.csv` | 55 rows x 6 cols | job, model, n_korb, ifaces, n_DS1, n_DS2 |
| `all_169_functional_clash_free.csv` | 169 rows x 23 cols | model, confidence_score, iptm, mean_plddt, kAkB_pdockq2_max, kAkB_ipsae_max ... |
| `angle_vs_curvature.csv` | 800 rows x 13 cols | arm, model, cleft, ds1_kora_angle, linker_contacts, seated ... |
| `architecture_classes.csv` | 620 rows x 9 cols | arm, model, n_links, n_strong, arch_all, arch_strong ... |
| `arm_best_models.csv` | 5 rows x 13 cols | arm, model, hooks, topology, clefts, constraints ... |
| `arm_comparison.csv` | 5 rows x 14 cols | arm, restraints, n, best_conf, median_conf, any_hook_pct ... |
| `arm_comparison_filtered.csv` | 15 rows x 9 cols | arm, min_hooks, n, pct, best_conf, median_straight ... |
| `arriving_candidates.csv` | 81 rows x 14 cols | dataset, model, dbd_to_dna_min, dbd_to_dna_max, hook_to_dna_min, hook_to_dna_max ... |
| `bridge_integrity.csv` | 682 rows x 7 cols | arm, model, dimer, cls, kora_kora_contacts, h69_n81_contacts ... |
| `buckle_check.csv` | 124 rows x 5 cols | structure, chain, bond, i, dist |
| `buckle_scan.csv` | 1004 rows x 10 cols | source, model, chain, bend_deg, bend_at, hb_O20_N24 ... |
| `check_hex_100bp.csv` | 50 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `check_probe5.csv` | 5 rows x 6 cols | model, confidence_score, ptm, iptm, protein_iptm, complex_plddt |
| `check_relaxed_b1.csv` | 100 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `check_relaxed_b2.csv` | 100 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `check_relaxed_chai.csv` | 20 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `check_tet_v0_allwedge.csv` | 100 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `check_tet_v1_noKorA.csv` | 100 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `check_tet_v2_oneside.csv` | 100 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `check_tet_v3_bothsides.csv` | 100 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `dbd_face_map.csv` | 29 rows x 4 cols | resid, face_angle_mean, face_angle_median, n |
| `dbd_face_pairs.csv` | 1122 rows x 6 cols | korb_resid, kora_resid, n_chains, frac, groove_frac, side |
| `dbd_kora_interface.csv` | 2558 rows x 11 cols | dataset, model, korb, kora, ncontacts, face_angle ... |
| `dbd_kora_pairs_dna.csv` | 1116 rows x 5 cols | korb_resid, kora_resid, n_models, frac_of_chains, groove_frac |
| `ds1_clash_detail.csv` | 12 rows x 6 cols | system, dist, kora, kora_part, dna, dna_part |
| `ds1_core_pairs_distances.csv` | 31 rows x 10 cols | resB, resnB, resC, resnC, occ, min_heavy ... |
| `ds2_unit_test.csv` | 1444 rows x 10 cols | dataset, model, iface, korA_dimer_contacts, grip_min, grip_both ... |
| `end_coordination.csv` | 1364 rows x 5 cols | arm, model, position, role, kora_linker_contacts |
| `farface_architecture.csv` | 2800 rows x 11 cols | dataset, model, chain, mode, rgr_in_groove, iface ... |
| `farface_validation.csv` | 2800 rows x 6 cols | dataset, model, chain, rgr_in_groove, n_far, n_wedge |
| `hook_divergence.csv` | 2079 rows x 11 cols | dataset, model, iface, sep_A, diverge_deg, hook_axis_deg ... |
| `kab_nodna_interfaces.csv` | 500 rows x 18 cols | model, n_AC, n_AD, n_BC, n_BD, korA_korB_contacts ... |
| `kab_pocket.csv` | 1500 rows x 16 cols | set, model, korB_iface, linker_both, lk_min, lk_max ... |
| `kink_helix1.csv` | 1004 rows x 8 cols | source, model, chain, kink_deg, kink_at, line_rms ... |
| `kora_groove_all.csv` | 2160 rows x 14 cols | ensemble, model, path, n_kora, bb_A, bb_B ... |
| `kora_groove_straddle.csv` | 200 rows x 9 cols | kora_major, kora_minor, kora_backbone, kora_major_min, dimers_reading, n_dimers ... |
| `kora_groove_tetramers.csv` | 620 rows x 9 cols | kora_major, kora_minor, kora_backbone, kora_major_min, dimers_reading, n_dimers ... |
| `kora_korb_pairs_groove.csv` | 1784 rows x 7 cols | korb_resid, kora_resid, region, n_chains, frac_of_chains, groove_frac ... |
| `kora_pairing.csv` | 868 rows x 9 cols | arm, model, dimer, partner1, partner2, cls ... |
| `kora_pairing_straddle.csv` | 328 rows x 9 cols | arm, model, dimer, partner1, partner2, cls ... |
| `korab_dimer_trw40_check.csv` | 195 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `korab_hexamer_90_check.csv` | 90 rows x 20 cols | model, n_korB, n_korA, n_dna, constraints_satisfied, constraints_total ... |
| `korb_boltz_tetramer_model_census.csv` | 500 rows x 7 cols | model, n_korb_interfaces, linear, kinds, neighbour_face_dots, Total_Bound_Chains ... |
| `korb_dimer_1000_interface_classes.csv` | 1000 rows x 13 cols | set, file, model, rank, n_pairs, n_iface_res ... |
| `newface_validation.csv` | 2800 rows x 6 cols | dataset, model, chain, rgr_in_groove, n_new, n_old |
| `prodigy_interface_energies.csv` | 6 rows x 15 cols | interface, chains, source, truncation, contacts, dG_kcal ... |
| `prodigy_nodna_energies.csv` | 4 rows x 6 cols | system, interface, truncation, contacts, dG_kcal, Kd_M |
| `prodigy_sources.csv` | 3 rows x 10 cols | interface, dataset, model, a, b, n ... |
| `relaxed_comparison.csv` | 4 rows x 11 cols | arm, n, canon, both_clefts, hooks_pct, four_hook ... |
| `rmsd_to_model56.csv` | 399 rows x 11 cols | arm, model, rmsd_prot, rmsd_korB, rmsd_dna, hooks ... |
| `rod_quality.csv` | 660 rows x 11 cols | ens, model, path, n_kora, rod_buried_mean, rod_buried_min ... |
| `rod_screen_all.csv` | 620 rows x 22 cols | n_links, extra_links, topology, chain_path, rod_valid, hooks40 ... |
| `rod_screen_straddle.csv` | 200 rows x 22 cols | n_links, extra_links, topology, chain_path, rod_valid, hooks40 ... |
| `screen2_KorAx2_KorBx2_DNA.csv` | 500 rows x 25 cols | n_clash20, n_clash18, n_clash15, n_clash20_interchain, n_clash20_protein_dna, min_dist_A ... |
| `straddle_tierA.csv` | 9 rows x 22 cols | n_links, extra_links, topology, chain_path, rod_valid, hooks40 ... |
| `straddle_vs_cis.csv` | 13 rows x 4 cols | metric, cis (relaxed60, n=200), straddle (n=200), p |
| `surface_availability.csv` | 20 rows x 6 cols | model, chain, DS1_core, DS1_all, DS2_core, DS2_all |
| `v0_clash_triage.csv` | 21 rows x 7 cols | model, n_clashes, worst_A, motif, backbone, peripheral ... |

