"""Supplementary Table 3: lines on 6 x 6 sites, summed over the distances and averaged over 1.0 <= t <= 1.2."""

from common import print_table
from results import exact, measured, published, random, summed, tensor


def rows():
    """(name, {(flux, U): value}) in the order of the paper."""
    lines = (
        ("published", published),
        ("random, paper", random["paper"]),
        ("exact circuit", exact["circuit"]),
        ("raw samples, all", measured["all"]),
        ("random, all", random["all_neighbours"]),
        ("tensor network", tensor),
    )
    # At U = 8 the shots cannot meet all constraints, so the paper leaves this entry out.
    return [
        (
            name,
            {
                (flux, U): summed(line, 6, flux, U)
                for flux in ("0", "pi")
                for U in (0, 4, 8)
                if (6, flux, U, 1.0) in line and not (name == "raw samples, all" and U == 8)
            },
        )
        for name, line in lines
    ]


def main():
    columns = [(flux, U) for flux in ("0", "pi") for U in (0, 4, 8)]
    print_table(
        "tableS3",
        ["|V_hd|", *[f"flux {flux}, U = {U}" for flux, U in columns]],
        [[name, *[f"{values[c]:.3f}" if c in values else "" for c in columns]] for name, values in rows()],
    )


if __name__ == "__main__":
    main()
