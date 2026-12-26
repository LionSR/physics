# Audit

Passed, 26 December 2026. The audited version has the digest 9142a124fa988767. The audit was made by an AI agent, an instance of Claude that did not write the comparison. It took five rounds, and the last one covered the changes after the fourth. This report sums up all of them. Nothing remains that must change before publication.

## What was checked, and how

- **Sources.** I compared names, panels, values, errors and units with the article, its source data, the vector graphics of the arXiv version and the dissertation of D. Bourgund. The formula for the offset gives all eight published offsets to 0.0001. My own reading of the map of the mean density agrees with the table to 0.004 (root mean square), and the picture in the journal gives the same difference between neighbouring chains, 0.030(3).
- **Commands.** In fresh environments the four figures and eight recreated tables are byte-identical to the shipped ones. `checks.py` prints every row of every table in the texts, and `check_claims.py` finds no error.
- **Differences to the experiment.** My own programs start from the source data and the samples of the tensor network and give the values of Tables 1, 2, S1 and S2. With the exchange only, the excess is 1.8 to 2.2 times its error two chains apart and 3.1 to 3.2 times three chains apart. With the effect of the bond dimension it is 1.4 to 1.6 and 2.5 times.
- **Hopping over two chains.** My own exact solution of three sites gives 93 Hz between higher and 5 Hz between lower chains, and 22 Hz for the simple estimate.
- **Visible virtual hops.** My own images for 4 × 3 sites agree with the table to 0.001 between neighbouring chains. If all virtual hops were visible, a lower chain would hold 0.06 to 0.07 more atoms per site than a higher one in my complete Hubbard model with four chains. The report has 0.06 to 0.08. With two standard errors its limit "about half" would be about 60%. On 2 × 3 sites the change of the correlations across the chains is proportional to the visible share to 0.003.
- **Preparation.** My own time evolution on 4 × 3 sites gives 50% to 54% of the repulsion at the end of the ramp. The report has 48%, with a range from 36% to 62%.
- **Preparation and visible hops together.** This estimate is new, and I tested it in three ways. First, my own evaluation also gives 2.8 and 3.5 times the error. Second, I calculated the change by visible hops after the ramp, on 2 × 3, 3 × 3 and 4 × 3 sites. Between two higher chains it is 66% to 81% of the change in the thermal state with the same energy. This leaves 3.1 to 4.3 times the error, so "about three to four times" is fair. The reason in the details is right, because the energy of the hopping between two higher chains has reached only 77% to 86% of its thermal value at the end of the ramp. Third, I froze the complete Hubbard model on 2 × 3 and 3 × 3 sites within 0.45 to 0.7 ms, which leaves about half of the virtual hops. Across the chains the image then agrees to 0.004 with the correlations at the end of the ramp plus the same share of the change. The combination is therefore consistent.
- **Check program.** `check_claims.py` noticed 102 of 115 altered statements and values in the fourth round. In the last round it noticed 48 of 59, among them all 13 that it had missed before.
- **Texts.** I read all changed passages. Conditions, credit to the authors, names and references agree between the report, the details, the checks and the guides.

**Not checked:** the images of the experiment, the published simulation itself, the tensors and the programs that made and sampled them, `network_energy.csv`, and the peer review file. The long exact runs were repeated only on smaller lattices or with my own programs, as listed above. Most tables that need the package for exact diagonalization were not recreated.

## The ten questions

1. **Yes.** The report also states correctly how the authors explain the differences to their simulation.
2. **Yes.** Tables and captions name the origin of the values.
3. **Yes.** The assumption behind the new estimate is stated in the details.
4. **Yes.** Nothing is fitted to the compared correlations. The places of the additional empty sites are an assumption, and the report shows three cases.
5. **Yes**, apart from the rounding in the first point below.
6. **Yes.** Both models of the tensor network are compared at the same six dopings and two temperatures. The folder says why the lower dopings and the other densities of the published simulation are left out.
7. **Yes.** The tests with a larger bond dimension and with exact solutions could have failed. The report says that most of them belong to other densities or smaller lattices.
8. **Yes.** The states of the tensor network cannot be recalculated from the folder, which the report says.
9. **Yes.** Several calculations were repeated from scratch, as listed above.
10. **Yes.** The conclusions name their conditions, and the limits name the main uncertainties.

## Smaller points that remain

None of them changes a conclusion.

1. Line 101 of `paper/report.md` does not name the distance, and "about a quarter" is the mean over both temperatures. The calculation gives a fifth of the measured attraction at $T=0.40t_x$ and a third at $0.33t_x$. The details, to which the line refers, do not contain this value. Proposed text: "Two chains apart, about three to four times the error is then left, and the calculated attraction between neighbouring chains is only a fifth to a third of the measured one." The same share stands in line 80 and in `AGENTS.md`, line 40.
2. The details (line 56) say that the change is smaller after the ramp, but give no number. They could refer to the 66% to 81% of this audit.
3. "The mean density excludes it" (`supplementary/checks.md`, line 7) holds only under the three assumptions that the details name.
4. `check_claims.py` does not test some new explanations in words, for example that the correlations after a fast freezing are close to those at the end of the ramp.

**Earlier rounds.** The first round found 23 points, among them a misstated conclusion of the authors, places of the empty sites that were assumed as a fact, and incomplete Hamiltonians. The second found 10, among them one-sided evidence on these places. The third found six, among them the limit that the published mean density sets. The fourth found three statements that had to change: an estimate without its assumption and its values, a weakened conclusion of the authors, and a key result that holds only for random places. All of them were corrected.
