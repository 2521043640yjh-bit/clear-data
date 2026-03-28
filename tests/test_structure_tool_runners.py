from __future__ import annotations

from pathlib import Path

from structure_tool_runners import compute_surface_complementarity, count_interface_hbonds, parse_pqr_atoms


def test_parse_pqr_atoms_handles_fixed_width_lines(tmp_path: Path) -> None:
    pqr_path = tmp_path / "sample.pqr"
    pqr_path.write_text(
        "\n".join(
            [
                "ATOM      1  N   GLU C  85     -36.398  26.737 -34.313  0.0017 1.8240",
                "ATOM      2  CA  GLN     9     -54.819  39.581   2.019  0.1493 1.8240",
                "ATOM      3  C   GLY A  7A      52.448-100.112  13.450  0.0000 1.9080",
            ]
        ),
        encoding="utf-8",
    )

    atoms = parse_pqr_atoms(pqr_path)

    assert len(atoms) == 3
    assert atoms[0]["residue_match_key"] == "C:85:GLU"
    assert atoms[1]["residue_match_key"] == ":9:GLN"
    assert atoms[2]["residue_match_key"] == "A:7:GLY"


def test_count_interface_hbonds_counts_cross_chain_non_water_only(tmp_path: Path) -> None:
    hb2_path = tmp_path / "sample.hb2"
    hb2_path.write_text(
        "\n".join(
            [
                "L0003-VAL N   A0120-ASP O   2.82 MS  23  5.20 171.5  1.96 125.2 126.3     9",
                "A0121-SER N   L0044-TYR O   3.01 SM  12  5.20 160.0  2.01 120.0 130.0    10",
                "L0001-ASP N   L0447-HOH O   3.03 MH  -2 -1.00 143.8  2.27  -1.0  -1.0     1",
                "L0005-THR N   L0024-ARG O   2.90 MM  19  5.20 160.5  2.08 152.3 157.3    14",
            ]
        ),
        encoding="utf-8",
    )

    count = count_interface_hbonds(
        hb2_path,
        antigen_chains={"A"},
        receptor_chains={"L"},
    )

    assert count == 2


def test_compute_surface_complementarity_rewards_close_opposing_normals() -> None:
    antigen_vertices = [
        {
            "coord": [0.0, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "residue_match_key": "A:10:GLY",
        },
        {
            "coord": [0.0, 1.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "residue_match_key": "A:10:GLY",
        },
    ]
    receptor_vertices = [
        {
            "coord": [1.2, 0.0, 0.0],
            "normal": [-1.0, 0.0, 0.0],
            "residue_match_key": "B:25:TYR",
        },
        {
            "coord": [1.2, 1.0, 0.0],
            "normal": [-1.0, 0.0, 0.0],
            "residue_match_key": "B:25:TYR",
        },
    ]

    score = compute_surface_complementarity(
        antigen_vertices,
        receptor_vertices,
        antigen_residue_keys={"A:10:GLY"},
        receptor_residue_keys={"B:25:TYR"},
    )

    assert score is not None
    assert 0.6 < score <= 1.0


def test_compute_surface_complementarity_returns_none_when_surfaces_do_not_meet() -> None:
    antigen_vertices = [
        {
            "coord": [0.0, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "residue_match_key": "A:10:GLY",
        }
    ]
    receptor_vertices = [
        {
            "coord": [10.0, 0.0, 0.0],
            "normal": [-1.0, 0.0, 0.0],
            "residue_match_key": "B:25:TYR",
        }
    ]

    assert (
        compute_surface_complementarity(
            antigen_vertices,
            receptor_vertices,
            antigen_residue_keys={"A:10:GLY"},
            receptor_residue_keys={"B:25:TYR"},
        )
        is None
    )
