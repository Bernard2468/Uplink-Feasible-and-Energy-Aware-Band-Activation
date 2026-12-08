# Commit identifiers before and after 8 December 2026

On 8 December 2026 the commit messages of this repository were edited to remove a co-author line. No file
was changed: each new commit has exactly the same tree (the same file contents), author, date and subject as
the commit it replaces. The result manifests (`git_head_at_run`) and the protocols in `docs/` were written before
the edit and therefore cite the original identifiers. This table gives the current identifier of each one.

| Date | Original | Current | Subject |
|---|---|---|---|
| 2026-11-06 | `63fae99` | `63fae99` | Installation and gates test passed succesfully |
| 2026-11-06 | `22da348` | `44ee200` | Phase 2: causal baselines, pinned NR commit, Sionna RT gates E0/E0b |
| 2026-11-06 | `ad10433` | `8ff19af` | E1a.1: fixed-position 3.5/7.2 GHz propagation; Sionna NLOS limit found |
| 2026-11-06 | `c92d898` | `a95d2d2` | E1: sourced link-budget parameters from ITU-R M.2412 Table 5(b) |
| 2026-11-06 | `3e94697` | `8cb1ec7` | E1.1 + E1.2: frozen geometry and geometry-conditioned TR 38.901 UMa model |
| 2026-11-06 | `54a2aef` | `1f5a21c` | E1: LF CSV output and byte-deterministic gzip so hashes survive a clone |
| 2026-11-06 | `472e094` | `05d71a9` | E1.3 pre-registration: link-budget model, profiles, checks (before first run) |
| 2026-11-06 | `13360ff` | `470cd3f` | E1.3 fix: uplink record SNR, noise and bandwidth from one allocation |
| 2026-11-06 | `b839343` | `674735d` | E1.3 results: uplink is the binding direction; K2 window equals 6.27 dB |
| 2026-11-07 | `7f3d402` | `ce41cbc` | E1.4 pre-registration: antenna regimes A/B/C and O2I states (before first run) |
| 2026-11-07 | `bfff84b` | `8724dcc` | E1.4 amendment 1: complete the class partition (K6) after run 1 failed N8 |
| 2026-11-07 | `5f06b14` | `7f45de3` | E1.4 results: arrays close every link; the UE uplink binds on both carriers |
| 2026-11-07 | `cefc482` | `d81604d` | E1.5 protocol and E1.5.0 pre-registration (before first run) |
| 2026-11-07 | `3013611` | `1806b56` | E1.5.0 results: Release 19 changes little; F2 vs F3 is the open question |
| 2026-11-07 | `d67997d` | `d1dc6db` | E1.5.1 pre-registration: deterministic 5G-LENA vs Python SNR (before first run) |
| 2026-11-07 | `2d8cd06` | `b50e465` | E1.5.1 amendment 1: fix the instrument after run 1 (no result seen) |
| 2026-11-07 | `2534cb8` | `b93de3c` | E1.5.1: fix --tddPattern argument quoting (run 2 aborted at start) |
| 2026-11-07 | `75d3eee` | `166f921` | E1.5.1 amendment 2: remove UL overload after run 3 failed V2/V5 |
| 2026-11-07 | `ed58ddc` | `f24ddce` | E1.5.1 results: FAILED (TDMA coverage); 5G-LENA SNR = Python to 1e-14 dB |
| 2026-11-07 | `0ed9ec2` | `253b6a1` | E1.5 protocol: DL SNR bound 3.1e-14 dB (measured 3.02e-14; 3.0e-14 understated it) |
| 2026-11-07 | `40cb4f6` | `451005c` | E1.5.1 erratum 1: count UL TBs by (RNTI, time), not trace rows |
| 2026-11-07 | `8914e47` | `4ef8425` | E1.5.1-D pre-registration: TDMA UL starvation diagnostic |
| 2026-11-07 | `9c0fd3b` | `84d3b72` | E1.5.1-D results: all predictions held; TDMA UL starvation explained |
| 2026-11-07 | `6dd5b6a` | `299b3f5` | E1.5.2-0 pre-registration: antenna and beamforming conventions |
| 2026-11-07 | `58872cc` | `9260b93` | E1.5.2-0 amendment 1: wrap sector bearings to [-180, 180) deg |
| 2026-11-07 | `135f288` | `fadb319` | E1.5.2-0 amendment 2: TDMA DL in the NR identity runs (V0) |
| 2026-11-07 | `8e4986d` | `0897de5` | E1.5.2-0 results: PASSED (run 3); NR DirectPath anti-matched on rx side |
| 2026-11-07 | `76e0e72` | `1372214` | Draft 5G-LENA issue: DirectPath beam anti-matched on the receive side |
| 2026-11-08 | `108524d` | `95e4088` | E1.5.2-1 pre-registration: realised gNB gain, codebook and single-beam bound |
| 2026-11-08 | `be9fa90` | `05fe316` | E1.5.2-1 results: PASSED in run 1; realised gNB gain model for E1.5.5/E1c |
| 2026-11-08 | `132dc5c` | `171136f` | E1.5.4-0 pre-registration: OFDMA co-scheduling under DirectPath beams |
| 2026-11-08 | `df030b5` | `2ce5bc6` | E1.5.4-0 amendment 1: J3 covers new data only; hazard 14 separated from P4 |
| 2026-11-08 | `7720756` | `326eac7` | E1.5.4-0 results (run 2): not established (P4a); run-2 discrepancy explained |
| 2026-11-08 | `ffc7e9b` | `e87192a` | E1.5.3 pre-registration: single-UE NR link mapping vs TR 36.942 |
| 2026-11-09 | `a33d1ea` | `083df95` | E1.5.3 results: PASSED in run 1; NR link mapping replaces TR 36.942 |
| 2026-11-09 | `488193d` | `2c76a02` | E1.5.3a pre-registration: hazard 16 AMC replay and C-AMC link mapping |
| 2026-11-09 | `0c257a1` | `324da1e` | E1.5.3a results: PASSED in run 1; hazard 16 diagnosed, C-AMC mapping |
| 2026-11-09 | `dacf586` | `ed2da61` | E1.5.4 pre-registration: ten-UE packet test of F2 and F3 |
| 2026-11-09 | `22be7ee` | `c55e93a` | E1.5.4 results (run 2): gates passed; F2 and F3 hold at packet level |
| 2026-11-09 | `9385880` | `d47da97` | E1.5.5 pre-registration: reclassification of the E1.4 records |
| 2026-11-09 | `5f0e293` | `8635a64` | E1.5.5 results: gates passed; E1.5 reclassification of the E1.4 records |
| 2026-11-09 | `b7d5531` | `4971be9` | E1c.1 pre-registration: single-site area maps with the E1.5 model |
| 2026-11-09 | `5bcc341` | `728b0f8` | E1c.1: load the npz inputs into memory once (performance only) |
| 2026-11-09 | `a666cd7` | `1d3349f` | E1c.1: raw map coordinates indexed by point id (reporting fix) |
| 2026-11-09 | `72bc6ee` | `518f1a8` | E1c.1 results (run 3): gates passed; single-site area maps |
| 2026-11-09 | `4823444` | `ff20117` | E1c.2 pre-registration: 19-site SINR feasibility with the E1.5 model |
| 2026-11-09 | `e3e1c3f` | `5c94cfe` | E1c.2 results (run 1): gates passed; P1 held |
| 2026-11-09 | `6d9b9b9` | `ea3378d` | E1c.3 pre-registration: directional (per-beam) interference |
| 2026-11-09 | `c497d76` | `7784387` | E1c.3 results (run 1): gates passed; P1 failed (median clause), P2 held |
| 2026-11-09 | `2976d79` | `7ff0e22` | Phase 3 design proposal (P3.0): verified energy-model sources |
| 2026-11-09 | `0a26925` | `9233e69` | Phase 3 design proposal revision 1 (P3.0 rev 1) after audit; E1c.3 erratum |
| 2026-11-09 | `31aa0a4` | `007b99d` | P3.1 pre-registration: source-reproduced hardware energy models |
| 2026-11-09 | `bc2d8af` | `d82aac6` | P3.1 run 1 FAILED (J1, R1, R2); diagnosis and amendment 1 |
| 2026-11-09 | `33c0696` | `6c8f065` | P3.1 results (run 2): all amendment-1 gates passed |
| 2026-11-09 | `a1919f3` | `3b26966` | P3.0 revision 2 and P3.2a pre-registration: coupled radio engine |
| 2026-11-09 | `86df67d` | `487c258` | P3.2a run 1 crashed at setup; amendment 1 (type fix, smoke mode) |
| 2026-11-09 | `6846ca8` | `f0dcd38` | P3.2a results (run 2): all gates passed; P1 held, P2 failed; D14 admissible |
| 2026-11-10 | `55353d6` | `b57964b` | P3.0 revision 3 and P3.2b pre-registration: traffic and resource layer |
| 2026-11-10 | `60b358b` | `77586e1` | P3.2b run 1 (gates B0-B8 passed) and amendment 1: UL admission point |
| 2026-11-10 | `3af70ab` | `af06bf1` | P3.2b run 2 (result of record): gates B0-B9 passed; P1 failed, P2 and P3 held |
| 2026-11-10 | `d391b2f` | `6e2a521` | P3.0 revision 4 and P3.2c pre-registration: energy and service ledger |
| 2026-11-10 | `8468962` | `39b5c93` | P3.2c run 1 (result of record): gates E0-E8 passed; E-P1 to E-P3 held |
| 2026-11-10 | `b6cd066` | `bb8494a` | P3.0 revision 5 and P3.3 pre-registration: controllers on Milan traces |
| 2026-11-10 | `f3093a3` | `030f4ca` | P3.3 run 1 (gates F0-F10 passed) and amendment 1: all eight patterns |
| 2026-11-11 | `af645f4` | `0cd8c32` | P3.3 run 2 (result of record): gates F0-F11 passed; controllers frozen |
| 2026-11-11 | `e55fd3a` | `b13903a` | P3.4 pre-registration: held-out test of the frozen P3.3 controllers |
| 2026-11-11 | `1dfbc03` | `c695641` | P3.4 run 1 (result of record): gates G0-G10 passed; H1, H2, H4, Q3 held |
| 2026-11-11 | `62edb2b` | `2ef951e` | Publication-readiness audit (§10) and frozen-results figure scripts |
| 2026-11-11 | `6f2e231` | `4c75e40` | Figures 4-8 from the frozen P3.3/P3.4 outputs: 90/90 verification checks |
| 2026-11-11 | `a88db7d` | `b963df8` | Figure 1-3 scripts; correct the §10.4 frame statement (§10.7) |
| 2026-11-11 | `6b1e075` | `e606417` | Figures 1-3 from the validated outputs: 279/279 verification checks |
| 2026-11-11 | `008870b` | `677d3d9` | Single-panel Figures 1 and 2 (user decision, §10.9): scripts and record |
| 2026-11-11 | `8d1b95b` | `ee22547` | Single-panel Figures 1 and 2: outputs (193/193 checks); fix 4-8 verifier |
| 2026-11-13 | `b3aba45` | `45a8267` | Figure 7 in colour, Figure 8 on one grid (§10.10): scripts and record |
| 2026-11-13 | `c8ff596` | `c7637bf` | Figure 7 in colour, Figure 8 on one grid: outputs (95/95 + 193/193) |
| 2026-11-13 | `2752e64` | `8a2dbd9` | Manuscript draft (IEEEtran, 12 pages): every number generated and verified |
| 2026-11-13 | `65126f5` | `b02719a` | Figure 2 in colour (§10.12): one validated hue per interference model |
| 2026-11-13 | `c3e3173` | `e8298bd` | Manuscript = the author's final version in LaTeX (§10.13-10.14) |
| 2026-11-13 | `f86ae33` | `e603205` | Title page: placeholder footnote removed (author request) |
| 2026-11-14 | `9f398bc` | `d2eb3e4` | Stop tracking paper/ and scripts/paper/ (author request) |
| 2026-11-14 | `81f3e65` | `a9367d2` | Ignore paper/ and scripts/paper/ (author request) |
| 2026-11-14 | `7d3ed5c` | `e3c4126` | Protocol: paper/ and scripts/paper/ kept outside git (author request) |
| 2026-11-14 | `bccf854` | `ba38cc1` | Protocol: Fig. 1 corrected to match the study (§10.15) |
| 2026-12-08 | `591fadc` | `721555f` | final commit |

Full 40-character identifiers, one pair per line (original, current), are in `docs/commit_map.txt`.
