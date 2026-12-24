# Limits and weak points

**What is computed.** The solver gives averages of one and two occupations for the circuit of the experiment, from the Neel state, for 60 sites and 30 steps at J dt = 0.2. It does not draw samples of outcomes. The second initial state of the experiment, a Neel state with a vacancy, was not computed. All results describe the circuit. Its difference from the Hubbard model in continuous time is not part of the errors. At U = 2J and J dt = 0.2 it is 0.011 for occupations and 0.008 for pairs on 10 sites (`data/continuous.csv`), as large as the errors of the processor.

**No error bound.** The truncation has no rigorous bound. The errors are measured against exact states of 16 sites, against free fermions at 60 sites, and at other phases against a second approximate calculation, the transverse contraction. This reference shares the gate matrices and the final projection with the solver, but not the truncation. At phases 0 and pi its errors are 0.0001 (occupations) and 0.0006 (pairs) at rank 320, and 0.0001 and 0.0003 at rank 448. At the six other phases where both ranks were run it changes by at most 0.0003 between them.

**Slow convergence with the rank.** At phase 0.4 the errors fall from 0.0026 and 0.0023 at rank 96 to 0.0012 and 0.0010 at rank 384, while the time grows 36 times. They do not always fall: at phase pi/2, rank 192 has larger errors (0.0074 and 0.0054) than rank 128 (0.0058 and 0.0044). The difference between two ranks is therefore not a safe estimate of the error.

**Tuned weights.** The four weights and the schedule of the rank were chosen on 16 sites at phase 0.4 by comparison with exact results. The errors of that case are no independent test. Those at 60 sites and at other phases are.

**Windows are better at strong interaction.** From about phase 0.8 on, windows of 14 sites have smaller errors than moments of rank 96 for both quantities, for example 0.0022 and 0.0027 against 0.0082 and 0.0062 at phase 1.0. Rank 192 is also worse than windows at 0.8 and pi/2, and takes twice the time. The better of both methods has errors of at most 0.0039 for each quantity at each phase.

**Short chains and phases near pi.** On 16 sites the errors of pairs with rank 96 are larger than on 60 sites at every phase, and those of occupations below phase 0.8. They are 0.0039 and 0.0047 at phase 0.4, and 0.0034 and 0.0104 at phase 0. At phase pi they are 0.022 and 0.020 with rank 96 and still 0.017 and 0.016 with rank 384. There the interaction turns every short product with an odd number of operators on a site into its complement, and the weights lose their advantage. Eq. (2) avoids this region.

**Rounding.** Rounding decides between directions of nearly equal weight. The same program with rank 96 on two computers gave tables whose entries differ by up to 0.004, within the error of the truncation.

**Windows.** The times are those of our own implementation on one CPU core. The authors of arXiv:2612.29058 report 5.0 to 6.6 s for windows of 14 sites on a laptop with a graphics processor. We did not use their corrections for the surroundings of a window.

**Comparison with the processor.** We used the published values with full error mitigation. The authors state 265 s for them and 166 s for the circuits alone (30 circuits with 20,000 shots each). The raw values have errors of 0.0130 and 0.0105. The statistical error of 20,000 shots is at most 0.0035 for one raw occupation, and the recovery of the decay stretches it by up to 1.6. If the symmetries that we impose on our own values are imposed on the processor as well, its errors are 0.0080 and 0.0063. The solver is then 3.0 and 2.7 times more accurate.

**Novelty.** Two literature searches found no earlier statement of Eq. (2). This is not a claim of priority.

**Checks.** AI assistants (ChatGPT and Claude) developed the solver and the proof, ran the calculations and drafted the text. The theorem was tested with two programs that share no code. A separate session of one of these assistants audited the letter. It had its own programs for the theorem, exact states, windows, free fermions, the comparison with continuous time and the errors. For the moments and the transverse contraction it ran copies of ours. We corrected what it found. `check_claims.py` recomputes the numbers from the tables. No human has checked the results.
