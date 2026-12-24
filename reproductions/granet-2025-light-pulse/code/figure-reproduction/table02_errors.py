"""Table 2: four kinds of errors after the pulse, for the exact circuit and the device."""
from common import read
from compare import PULSE, predict, tables
from table01_values import short, show

QUANTITIES = {"staggered": "Staggered sum", "doublons": "Doublon density", "distance1": "Part from nearest neighbours", "distance2": "Part from distance two"}


def twenty_sites(circuit="light-2", step=2):
    """Change from the two clusters of 16 sites to 20 sites, both without the last spin rotation of the preparation."""
    values = {(r["cluster"], r["observable"]): r["value"] for r in read("size_check.csv") if (r["circuit"], r["step"]) == (circuit, step)}
    return {name: values["20 sites", name] - (values["4x4", name] + values["tilted", name]) / 2 for name in QUANTITIES}


def errors():
    """Statistical errors (raw, mitigated), lattice (two shapes, 20 sites), time steps, and raw value minus exact circuit with its error."""
    measured, circuits = tables()
    larger = twenty_sites()
    for name in QUANTITIES:
        exact, shapes = predict(circuits, "light-2", PULSE, name)
        raw, error = measured["pulse", name]
        mitigated = measured.get(("pulse", f"{name}_mitigated"), (None, None))[1]
        yield name, error, mitigated, shapes, larger[name], exact - predict(circuits, "light-24", PULSE, name)[0], raw - exact


def lines():
    """The rows of the table in Markdown."""
    for name, error, mitigated, shapes, larger, steps, offset in errors():
        statistics = [f"{e:.2g}" if e else "not published" for e in (error, mitigated)]
        yield f"| {QUANTITIES[name]} | {statistics[0]} | {statistics[1]} | {shapes:.4f} | {abs(larger):.4f} | {steps:.3f} | {short(offset, error)} |"


if __name__ == "__main__":
    show("\n".join(lines()), "table02_errors.md")
