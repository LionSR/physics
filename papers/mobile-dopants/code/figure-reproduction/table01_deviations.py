"""Table I: deviation (%) of the correlations next to one hole, for t' = 0.14t / -0.14t. Prints the table and writes it to generated/table01.txt."""
from common import OUTPUT
from results import TEMPERATURES, deviation, local_near, model_deviation

ROWS = [(f"Eq. (2), {sites} sites, {name}", lambda t, T, sites=sites, boundary=boundary: deviation(local_near, sites, t, T, boundary=boundary))
        for sites in (20, 16) for boundary, name in (("mean", "mean over boundaries"), ("periodic", "periodic reference"))]
ROWS.append(("Model vs. Hubbard, 12 sites", model_deviation))

lines = [f"{'':<42}" + "".join(f"{f'T = {T:.2f}t':>12}" for T in TEMPERATURES)]
for name, found in ROWS:
    lines.append(f"{name:<42}" + "".join(f"{' / '.join(f'{100 * found(t, T):.0f}' for t in (0.14, -0.14)):>12}" for T in TEMPERATURES))
OUTPUT.mkdir(exist_ok=True)
(OUTPUT / "table01.txt").write_text("\n".join(lines) + "\n")
print(*lines, sep="\n")
