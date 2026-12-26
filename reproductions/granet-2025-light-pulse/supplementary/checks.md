# Checks and limits with their numbers

Figure, table, section and equation numbers with S are those of arXiv:2511.02125v3. All values are per site, and times are in units of $1/t$. `code/figure-reproduction/checks.py` tests the numbers of this file that follow from the tables in `data/`. `code/src/extract.py` makes the comparisons with the released programs and shots and stops with an error if one of them fails.

## Checks

- **Published exact values.** The paper gives exact values for the 4 × 4 lattice, in Fig. S22(a) for nearest neighbours and in Fig. S24 between the site $(0,0)$ and the site $(x,y)$, for periodic boundaries. The table compares them with our averages over all sites.

  | Figure | Steps | $(x,y)$ | Published | Our average |
  |---|---:|---|---:|---:|
  | S22(a) | 0 | $(1, 0)$ | −0.0172966 | −0.0172966 |
  | S24(a) | 0 | $(1, 0)$ | 0.0172966 | 0.0172966 |
  | S24(b) | 1 | $(0, 0)$ | 0.3953435 | 0.3954472 |
  | S24(c) | 1 | $(1, 1)$ | 0.0224613 | 0.0224526 |
  | S24(d) | 1 | $(1, 3)$ | −0.0231096 | −0.0232057 |
  | S24(e) | 2 | $(1, 0)$ | 0.0303188 | 0.0303188 |
  | S24(f) | 2 | $(1, 1)$ | −0.0223663 | −0.0224271 |
  | S24(g) | 2 | $(2, 0)$ | −0.0292007 | −0.0288664 |
  | S24(h) | 3 | $(2, 0)$ | −0.0191294 | −0.0191457 |

  In S22(a), S24(a) and S24(e) all sites are equivalent, and the values agree within $3\times10^{-8}$. In the other six they are not, and the averages differ by at most $3.4\times10^{-4}$. A version of the separate program described below that keeps the site $(0,0)$ apart gives all eight values of Fig. S24 within $7\times10^{-7}$ in single precision and within $3\times10^{-8}$ in double precision. This version is not part of this folder. Step 3 is the first one after the pulse, so S24(h) also tests the sign of the hopping there (see `supplementary/panels.md`). The caption of Fig. S22(a) assigns its value to the state after the pulse, but the title of the panel names the state before it, and so does the comparison with Fig. S24. We reverse the sign of our value in this row. The published sign fits an operator with the factor $(-1)^{x+y}$.
- **Published value for 36 sites.** Fig. S6(b) shows how noise lowers the correlation of nearest neighbours before the pulse, starting from its value without noise. We read 0.0173 from the vector graphics. Our average on 16 sites is 0.0174.
- **QuSpin.** `code/src/check_quspin.py` repeats the circuits with two and three steps on eight sites, in the full space of eight electrons. It writes out the bonds, the plaquettes, the preparation and the measurement separately. The largest difference in 128 sets of correlations is $2.8\times10^{-15}$ (`data/quspin_check.csv`).
- **Separate program.** The audit of the earlier version of this comparison used its own program for 16 sites in single precision. It agrees within $2.3\times10^{-6}$ with all circuits in `data/displacements.csv` that have two steps in the pulse, which are 384 of the 576 rows. The other 192 rows belong to circuits with 12 steps. For the audit of this version the program was extended to them. For two of the eight combinations of lattice and boundaries it agrees with the stored results within $7\times10^{-6}$. These differences are rounding errors of single precision. In double precision, the circuits with the field along the diagonal and two or 12 steps agree within $2\times10^{-10}$ on the 4 × 4 lattice with periodic boundaries. The program is not part of this folder.
- **Programs on the device.** `extract.py` counts the angles of the two-qubit gates in the five programs that were sent to the device. They are those of our circuit, including the repeated interaction in the preparation. With the field along $x$, half of the hopping gates have the angle $0.8882\tau$ of the pulse and the other half the angle $\tau$ of the plain hopping, in line with Eqs. (S96) to (S98). The count ignores the signs and the order of the gates.
- **Released correlations and shots.** The parts from nearest neighbours and from distance two follow both from the released correlations and from the shots, and the two agree to rounding. The raw values in Fig. S19 agree with the shots within $10^{-4}$, which checks the scale of this figure.
- **Norm.** The norm of the prepared state differs from one by $9\times10^{-15}$ at most (`data/prepared.csv`).
- **Boundaries.** The staggered sum after the pulse lies between 0.366 and 0.403 for the four combinations of boundaries on the 4 × 4 lattice, and between 0.371 and 0.394 on the tilted one. The average over the four combinations reduces the difference between the lattices to 0.0004.
- **Larger lattice.** From 16 to 20 sites the averages change by less than the statistical errors of the raw values (see below).
- **Public estimate for 36 sites.** A [public comment](https://github.com/quantum-advantage-tracker/quantum-advantage-tracker.github.io/issues/259#issuecomment-6320169375) on this circuit gives 0.3844142 for the staggered sum after the pulse on the 4 × 4 lattice, and we obtain the same number. For 6 × 6 sites it gives 0.38364 with an estimated error of 0.005, and our mean of the two lattices is 0.3842. The comment describes the code as written by an AI system without human review and the error as conditional. We use its second value only as an indication that the lattice size matters little.

## Values on both lattices

The report quotes the mean of the two lattices of 16 sites and takes their difference as the numerical error (`data/circuits.csv`).

| Quantity | Time | Exact circuit, 4 × 4 | Exact circuit, tilted | Without light, 4 × 4 | Without light, tilted |
|---|---:|---:|---:|---:|---:|
| Staggered sum | 0 | 0.0736 | 0.0734 | 0.0736 | 0.0734 |
|  | 0.75 | 0.3844 | 0.3840 | 0.2509 | 0.2493 |
|  | 1.125 | 0.3061 | 0.3038 | 0.2705 | 0.2654 |
|  | 1.5 | 0.2826 | 0.2807 | 0.2386 | 0.2333 |
| Doublon density | 0 | 0.0396 | 0.0395 | 0.0396 | 0.0395 |
|  | 0.75 | 0.2917 | 0.2916 | 0.1593 | 0.1598 |
|  | 1.125 | 0.2636 | 0.2627 | 0.1698 | 0.1694 |
|  | 1.5 | 0.2623 | 0.2620 | 0.1567 | 0.1577 |
| Part from nearest neighbours | 0 | 0.0697 | 0.0696 | 0.0697 | 0.0696 |
|  | 0.75 | 0.1476 | 0.1485 | 0.1801 | 0.1755 |
|  | 1.125 | 0.0223 | 0.0273 | 0.1796 | 0.1794 |
|  | 1.5 | 0.0331 | 0.0342 | 0.1593 | 0.1544 |
| Part from distance two | 0 | 0.0038 | 0.0038 | 0.0038 | 0.0038 |
|  | 0.75 | 0.1936 | 0.1957 | 0.0241 | 0.0279 |
|  | 1.125 | 0.1428 | 0.1630 | 0.0495 | 0.0516 |
|  | 1.5 | 0.1401 | 0.1589 | 0.0484 | 0.0541 |

## Change from 16 to 20 sites

The numbers in brackets are the differences between the two lattices of 16 sites. All values here are without the last spin rotation of the preparation, which the program for 20 sites omits (`data/size_check.csv`).

| Quantity | Time | Exact circuit | Without light |
|---|---:|---:|---:|
| Staggered sum | 0 | −0.0002 (0.0002) | −0.0002 (0.0002) |
|  | 0.75 | −0.0007 (0.0004) | −0.0023 (0.0016) |
|  | 1.125 | −0.0042 (0.0023) | −0.0077 (0.0051) |
|  | 1.5 | −0.0018 (0.0019) | −0.0097 (0.0053) |
| Doublon density | 0 | −0.0001 (0.0001) | −0.0001 (0.0001) |
|  | 0.75 | −0.0002 (0.0001) | 0.0009 (0.0005) |
|  | 1.125 | −0.0016 (0.0009) | −0.0006 (0.0004) |
|  | 1.5 | 0.0000 (0.0004) | 0.0008 (0.0011) |
| Part from nearest neighbours | 0 | −0.0002 (0.0002) | −0.0002 (0.0002) |
|  | 0.75 | 0.0016 (0.0009) | −0.0073 (0.0046) |
|  | 1.125 | 0.0025 (0.0051) | −0.0083 (0.0002) |
|  | 1.5 | −0.0041 (0.0011) | −0.0113 (0.0049) |
| Part from distance two | 0 | 0.0000 (0.0000) | 0.0000 (0.0000) |
|  | 0.75 | 0.0017 (0.0021) | −0.0030 (0.0038) |
|  | 1.125 | 0.0035 (0.0202) | −0.0026 (0.0021) |
|  | 1.5 | 0.0020 (0.0187) | −0.0025 (0.0057) |

In 23 of the 32 cases the change is larger than the difference in brackets, which can therefore underestimate the effect of the lattice. All changes are smaller than the standard errors of the raw values. The largest one is 0.65 of a standard error, for nearest neighbours without light at the last time.

## Noise as one fraction

Suppose that noise moves the doublon density $d$ and the strength $e$ of η pairing by the same fraction towards 1/4, their value in a random state. The measured $d$ gives the fraction, and the staggered sum $2(d-e)$ follows (`data/noise.csv`). The errors contain only the statistical error of $d$.

| Time | Fraction | Staggered sum from this fraction | Raw value |
|---:|---:|---:|---:|
| 0 | 0.0377(73) | 0.07073(54) | 0.0500(48) |
| 0.75 | 0.308(57) | 0.266(22) | 0.266(25) |
| 1.125 | 0.51(24) | 0.150(72) | 0.115(39) |
| 1.5 | 0.27(26) | 0.206(74) | 0.132(43) |

After the pulse the estimate agrees with the raw value. Before the pulse it is too high by 4.4 standard errors. The same fraction gives 0.1025(84) for the part from nearest neighbours after the pulse, below the raw 0.148(12), and 0.135(11) for distance two, against 0.114(18). One fraction is therefore only a rough description. At the last two times $d$ is so close to 1/4 that it hardly determines the fraction. We do not count the estimate as agreement.

## Text and programs of the paper

We follow the released program for the half-filled lattice. It differs from the text in these points.

- **Interaction in the preparation.** Equations (5) and (S61) contain one interaction with the angle $\theta_\mathrm{int}=-0.978$. The program applies this interaction after each half of the hopping, so it acts twice.
- **Spin rotation.** In Eq. (5) the angle is $\theta_{S^x}=-0.0471$. The gates of the program have the angle $-2\theta_{S^x}=0.0943$ in the convention of that equation.
- **Hopping during the pulse.** The program uses $\pm0.7511+0.47413i$ for the two steps. The averages of $e^{iA(s)}$ are $\pm0.7516+0.4720i$. The circuits with more steps use exact averages.
- **Hopping after the pulse.** The program uses $+t$, whereas Section S9 leads to $-t$ (see `supplementary/panels.md`).
- **Sign of the time.** All exponents in Eq. (S87) have the opposite sign, compared with the program.
- **Number of shots.** The release has 225 shots for the circuit with one step after the pulse, and Section S12.2 mentions 215.

In the first half of a hopping step, the electrons with spin up hop on the plaquettes whose lower left corner has even coordinates, and those with spin down on the plaquettes whose corner has odd coordinates. In the second half they exchange plaquettes. There is no interaction between the two halves.

The names in `data/angles.csv` follow the program. `zz`, `x1`, `yy`, `x2` and `xx` are the angles of Eq. (3). `hopping`, `interaction` and `spin` belong to Eq. (5), where $\theta_\mathrm{int}$ is $-2$ times `interaction`. `tau` is the length of a time step, and `hopping_re` and `hopping_im` are the real and the imaginary part of the hopping in every step.

## Limits

- **Lattice.** The device has 36 sites. On both of our lattices four hops lead around the periodic boundary, and six hops on the device. The two halves of a hopping step therefore interfere in another way than on the device. For example, they commute on the 4 × 4 lattice with periodic boundaries and no field (Section S4.1), and not on 6 × 6 sites.
- **Noise.** We do not simulate it. The statements about the light use only that random errors weaken correlations and move the doublon density towards 1/4. A simulation of random errors on eight sites supports this (`supplementary/audit.md`). For the field along $x$ the noise reduces the part from distance two much more than that from nearest neighbours (see `supplementary/panels.md`), so it is not a uniform damping.
- **Mitigated values.** The authors sort the shots by the number of detected errors into two groups and extrapolate linearly to zero (Sections S3.4 and S3.5). The error bars do not include an error of this extrapolation. Applied to the released shots in the normalization of the raw values, this method gives 35/36 of all four mitigated staggered sums of Fig. S19 and of their errors. For the doublon densities it gives the values of Table S4. The points of Fig. S19 thus seem to be normalized differently, by at most 0.22 error bars. We keep the published numbers. With the other normalization the same seven of the eight mitigated values agree with the exact circuit. No mitigated values are published for the parts of the staggered sum and for the field along $x$.
- **No measurement without light.** Neither the paper nor the release contains such a run.
- **Statistics.** The errors are standard errors over 225 to 400 shots. Sites with a qubit that left its two states are left out, as in the raw values of the paper.

## How the work was done

AI assistants (Claude) wrote the programs, ran them and wrote the text under the direction of the author. No human has checked the results independently.

The comparison began as a record for the library [gaussianx](https://github.com/LionSR/gaussianx). On 22 December 2026 an instance of Claude that had not taken part in the work audited that record and passed it. No public report of this audit exists. The tables in `data/` are the audited ones, except for two that were added for this folder. `displacements.csv` comes from the stored results of the audited runs, and `published_steps.csv` from Fig. S24. `measured.csv` has an additional average over the same shots, the part from all larger distances. The report, the figures and the scripts in `code/figure-reproduction/` were rewritten for this folder, and the programs in `code/src/` were adapted to it. The old audit does not cover them. Another instance of Claude that did not write them audited this version on 24 December 2026 (`supplementary/audit.md`). It proposed the wording of the last corrections, and we compared them with the tables before we used them.

The tables were calculated with a development version of gaussianx. The version that this folder pins gives the same result in the comparison with QuSpin. For one part of the state on 16 sites, the one with four up electrons, both versions give the same correlations to rounding. The full runs were not repeated with the pinned version.
