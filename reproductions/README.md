# Reproductions of experiments

Each folder compares one published experiment with one or more theories. It is a complete publication in the [Agentic Publication Protocol](https://agenticpapers.app) (APP), like the folders in `papers/`, with its own report, code, data, environment and license. The authors of the experiments are not involved unless a folder says so.

A calculation can be repeated exactly. An experiment can only be compared with a model of it, and several theories may describe the same data. The rules below keep these comparisons fair.

## Rules

### 1. Choose the measurement

- Name the version of the paper, the figure and panel, and the measured quantity.
- Use the released data. Record their version, units, error bars and a checksum.
- If only the plot exists, digitize it and state the reading error, or compare by eye and say so.
- If the table and the plot disagree, leave the point inconclusive until the conflict is resolved.

### 2. State every theory

- Write down the Hamiltonian, the initial state or temperature, and the computed quantity, in the units of the experiment.
- Say what the theory assumes and what it leaves out, for example the trap, the preparation, decoherence or detection errors.
- If the paper names a term that the theory leaves out, estimate its effect on the compared quantity, for example on a small lattice. An agreement without this term does not confirm the theory.
- Take the couplings from the paper. Say which of them are measured, which are fitted and which are missing.
- Include the calculation published with the experiment as one of the theories if there is one.
- Search for calculations that were published after the experiment. Say what they already settle.

### 3. Separate calibration from prediction

- A measurement that sets a parameter, such as the temperature or the density, does not count as agreement.
- Test the calibrated theory on a different quantity without adjusting it again.
- Fix the points and the measure of the error before trying alternatives. Then change one assumption at a time and keep the runs that disagree.

### 4. Keep the errors apart

| Error | Origin |
|---|---|
| Experimental | reported error bar of the measurement |
| Numerical | sampling, time step, size of the basis or of the lattice |
| Parameter | uncertainty of the couplings, the temperature or the density |
| Model | physics that the Hamiltonian leaves out |

Only a converged calculation can reveal an error of the model.

### 5. Judge every point

| Outcome | When to use it |
|---|---|
| within, outside | The prediction is converged and the measurement has an error bar. Give the difference, prediction minus measurement. |
| inconclusive | The numerical error exceeds the error bar, the measurement has none, or an input is ambiguous. Give the reason. |
| no prediction | The theory gives no value there. Keep the measurement and say why. |

### 6. Compare theories fairly

- Score all theories on the same points and at the same parameters. Give the number of points, the number of predictions within the error bars and the mean absolute error in physical units.
- Leave calibration curves out of the ranking.
- Do not combine the best theory at each point into one curve.
- Look at the signed differences too. A small mean error can hide a systematic shift.
- Say which observations would not tell the theories apart.

### 7. Report the result

- Show the experiment and the theories on the same axes and in the same units.
- Say what agrees, what does not, and which check would settle the difference. A disagreement alone does not mean that the experiment or a theory is wrong.
- Have the comparison audited before it is merged, and again when its report or its data change.

## Tensor networks and variational Monte Carlo

The sampling error of a variational state does not show how far the state is from the true one. These calculations therefore need more than the rules above:

- State the lattice, its boundary, the number of atoms of each spin, the bond dimension or the number of parameters, the accuracy of the contraction, and how the state was prepared, for example by a simple update or by an optimization, and from which start.
- Give the energy next to a reference for the same lattice and boundary. A good energy does not guarantee good correlations, so test a correlation as well where its exact value is known, for example at half filling.
- Show at least two bond dimensions and two lattices, at the density and temperature of the comparison. The change between them belongs to the numerical error.
- Show how the correlation changes when the energy is lowered further. A state after a simple update can agree with an experiment although a state with a lower energy does not.
- Do not take the ground state for granted when the atoms have a low temperature. The ground state can have an order, for example stripes, that is already lost at this temperature.
- Average over a region like that of the experiment, and use the density of this region and not that of the whole lattice. On a small lattice, show how much the result changes with the region.
- A state can break a symmetry that the real system keeps, for example with a preferred spin direction. Average the correlation over all directions, so that $\tfrac43\langle\mathbf S_i\cdot\mathbf S_j\rangle$ replaces $4\langle S^z_iS^z_j\rangle$.
- Above zero temperature, say which ensemble the state describes and how its temperature was determined. A state that maximizes the Rényi-2 entropy at a given energy is not a thermal state. Compare it with the experiment at equal energy or entropy and not at an equal temperature parameter.
- Take the sampling error from independent chains.

Call the results preliminary until these points are met.

## Audit

A person or an agent that did not write the comparison checks it against the paper, the code and the tables. The auditor changes nothing and answers each question with yes, no or cannot tell. A "no" names the file and the line, and a "cannot tell" says what is missing. An audit judges whether the folder is accurate, so a comparison can pass although a theory disagrees with the experiment.

1. Are the experiment, its version, the panels and the compared quantities named correctly, and do the measured values, error bars and units agree with the released data or with the figures?
2. Is it clear which values are measured, which were published with the experiment and which are calculated here?
3. Are the Hamiltonian, the parameters, the temperature or initial state, and the approximations of every theory stated, and are they right?
4. Is every fitted or inferred parameter disclosed, and is no calibration counted as agreement?
5. Do the numbers in the report, its tables, figures and captions agree with `data/`, and do the statements in words follow from them, also for the points that the text does not mention?
6. Are the theories compared at the same points and parameters, and is every computed point shown or accounted for?
7. Are the numerical errors stated, and does every check include a case in which it could fail?
8. Do the documented commands run in a fresh environment and give the shipped figures and tables?
9. Does one fast calculation, repeated from scratch, agree with its stored value?
10. Do the conclusions and limits claim no more than the evidence supports?

The report of the audit is `supplementary/audit.md`. The field `audit` in the frontmatter of `AGENTS.md` names its date, its author and the digest of the audited report and data, which `scripts/check.py` prints. The status in the main README changes when the digest no longer matches. Never update a digest without a new audit.

## Format

`reproductions/<slug>/` has the layout of a paper folder ([COLLECTION.md](../COLLECTION.md)), with these additions:

- The slug names the first author, the year and the subject of the experiment.
- The canonical document is `paper/report.md` (`paper_format: "markdown"`), with Results before Methods, and the checks and limits at the end.
- GitHub drops the backslash in front of punctuation in a formula, and it reads `<` followed by a letter as HTML. Write `\thinspace`, `\lbrace`, `\Vert` and `\lt` instead. `scripts/check.py` finds such places.
- The frontmatter of `AGENTS.md` also has `experiment` (authors and arXiv number with its version) and `theories` (a list).
- `code/figure-reproduction/check_claims.py` recomputes the numbers of the report from `data/` and fails if one differs. It needs only `environment/requirements.txt`, and every pull request runs it.
- Code that serves one experiment stays in its folder. Code that is useful beyond it belongs in a library such as [gaussianx](https://github.com/LionSR/gaussianx), and the folder pins the version that it uses.
