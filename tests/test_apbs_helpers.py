from __future__ import annotations

from pathlib import Path

from structure_tool_runners import parse_multivalue_output, write_apbs_coords_csv, write_apbs_input


def test_write_apbs_input_contains_dx_write_statement(tmp_path: Path) -> None:
    input_path = tmp_path / "sample.in"
    write_apbs_input(
        "sample.pqr",
        input_path,
        dx_stem="sample_potential",
        fglen=(40.0, 40.0, 40.0),
        cglen=(60.0, 60.0, 60.0),
    )
    text = input_path.read_text(encoding="utf-8")

    assert "mol pqr sample.pqr" in text
    assert "write pot dx sample_potential" in text


def test_write_apbs_coords_csv_and_parse_multivalue_output(tmp_path: Path) -> None:
    coords_path = tmp_path / "coords.csv"
    write_apbs_coords_csv([(1.0, 2.0, 3.0), (-4.5, 0.25, 8.75)], coords_path)
    assert coords_path.read_text(encoding="utf-8").splitlines() == [
        "1.000000,2.000000,3.000000",
        "-4.500000,0.250000,8.750000",
    ]

    sampled_path = tmp_path / "sampled.csv"
    sampled_path.write_text(
        "\n".join(
            [
                "1.000000,2.000000,3.000000,0.1234",
                "-4.500000,0.250000,8.750000,-5.6789",
            ]
        ),
        encoding="utf-8",
    )

    assert parse_multivalue_output(sampled_path) == [0.1234, -5.6789]
