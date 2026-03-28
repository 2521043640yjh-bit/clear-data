from __future__ import annotations

import csv
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Iterable

import numpy as np


LEADING_INT_PATTERN = re.compile(r"^-?\d+")
PROJECT_ROOT = Path(__file__).resolve().parents[1]
APBS_BIN_DIR = PROJECT_ROOT / "tools" / "apbs" / "APBS-3.4.1.Windows" / "bin"
APBS_EXE = APBS_BIN_DIR / "apbs.exe"
APBS_MULTIVALUE_EXE = PROJECT_ROOT / "tools" / "apbs" / "APBS-3.4.1.Windows" / "share" / "apbs" / "tools" / "bin" / "Release" / "multivalue.exe"


def tool_available(name: str) -> bool:
    return shutil.which(name) is not None

def format_pdb_atom_name(atom_name: str) -> str:
    atom_name = atom_name.strip()
    if len(atom_name) >= 4:
        return atom_name[:4]
    if len(atom_name) == 1:
        return f" {atom_name}  "
    if len(atom_name) == 2:
        return f" {atom_name} "
    return f"{atom_name:<4}"


def write_pdb_from_atom_frame(atom_frame, output_path: Path, *, allowed_chains: set[str] | None = None) -> None:
    records = []
    filtered = atom_frame.copy()
    if allowed_chains is not None:
        filtered = filtered[filtered["chain_id"].fillna("").astype(str).isin(allowed_chains)].copy()
    filtered = filtered.reset_index(drop=True)

    for index, row in filtered.iterrows():
        record_name = str(row.get("group_pdb") or "ATOM").strip().upper()
        record_name = "HETATM" if record_name == "HETATM" else "ATOM"
        atom_name = str(row.get("atom_name") or "X").strip()
        alt_loc = " "
        res_name = str(row.get("res_name") or "UNK").strip()[:3]
        chain_id = str(row.get("chain_id") or " ")[:1]
        res_seq = int(float(row.get("res_seq") or 0))
        insertion = " "
        x = float(row.get("x") or 0.0)
        y = float(row.get("y") or 0.0)
        z = float(row.get("z") or 0.0)
        occupancy = float(row.get("occupancy") or 1.0)
        b_iso = float(row.get("b_iso") or 0.0)
        element = str(row.get("atom_element") or atom_name[:1]).strip()[:2].rjust(2)
        line = (
            f"{record_name:<6}{index + 1:5d} "
            f"{format_pdb_atom_name(atom_name):<4}{alt_loc}"
            f"{res_name:>3} {chain_id:1}{res_seq:4d}{insertion:1}   "
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
            f"{occupancy:6.2f}{b_iso:6.2f}"
            f"          {element:>2}\n"
        )
        records.append(line)

    records.append("END\n")
    output_path.write_text("".join(records), encoding="utf-8")


def export_pdb_variants(
    atom_frame,
    workdir: Path,
    *,
    antigen_chains: list[str],
    receptor_chains: list[str],
) -> dict[str, Path]:
    workdir.mkdir(parents=True, exist_ok=True)

    outputs = {
        "full_pdb": workdir / "complex_full.pdb",
        "antigen_pdb": workdir / "antigen_only.pdb",
        "receptor_pdb": workdir / "receptor_only.pdb",
    }
    write_pdb_from_atom_frame(
        atom_frame,
        outputs["full_pdb"],
        allowed_chains=set(antigen_chains).union(receptor_chains),
    )
    write_pdb_from_atom_frame(atom_frame, outputs["antigen_pdb"], allowed_chains=set(antigen_chains))
    write_pdb_from_atom_frame(atom_frame, outputs["receptor_pdb"], allowed_chains=set(receptor_chains))
    return outputs


def run_checked(command: list[str], cwd: Path) -> None:
    command_line = subprocess.list2cmdline(command)
    subprocess.run(
        ["cmd", "/c", command_line],
        cwd=cwd,
        check=True,
        capture_output=True,
        text=False,
    )


def ensure_hbplus_output(workdir: Path, pdb_path: Path) -> Path:
    hb2_path = workdir / f"{pdb_path.stem}.hb2"
    if hb2_path.exists():
        return hb2_path
    run_checked(["hbplus", pdb_path.name], cwd=workdir)
    return hb2_path


def parse_hb2_token(token: str) -> tuple[str, int, str] | None:
    token = token.strip()
    if len(token) < 6 or "-" not in token:
        return None
    chain = token[0]
    seq_part, residue_name = token[1:].split("-", 1)
    residue_name = residue_name.strip().upper()
    try:
        residue_number = int(seq_part)
    except ValueError:
        return None
    return chain, residue_number, residue_name


def count_interface_hbonds(
    hb2_path: Path,
    *,
    antigen_chains: set[str],
    receptor_chains: set[str],
) -> int:
    count = 0
    for line in hb2_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line or not line[0].isalnum():
            continue
        parts = line.split()
        if len(parts) < 4:
            continue
        donor = parse_hb2_token(parts[0])
        acceptor = parse_hb2_token(parts[2])
        if donor is None or acceptor is None:
            continue
        donor_chain, _, donor_resname = donor
        acceptor_chain, _, acceptor_resname = acceptor
        if donor_resname == "HOH" or acceptor_resname == "HOH":
            continue
        crosses_interface = (
            donor_chain in antigen_chains
            and acceptor_chain in receptor_chains
        ) or (
            donor_chain in receptor_chains
            and acceptor_chain in antigen_chains
        )
        if crosses_interface:
            count += 1
    return count


def ensure_pdb2pqr_outputs(workdir: Path, pdb_path: Path) -> tuple[Path, Path]:
    pqr_path = workdir / f"{pdb_path.stem}.pqr"
    log_path = workdir / f"{pdb_path.stem}.log"
    needs_refresh = True
    if pqr_path.exists():
        first_atom_line = next(
            (line for line in pqr_path.read_text(encoding="utf-8", errors="ignore").splitlines() if line.startswith(("ATOM", "HETATM"))),
            None,
        )
        if first_atom_line and len(first_atom_line.split()) >= 11:
            needs_refresh = False
    if not needs_refresh:
        return pqr_path, log_path
    run_checked(["pdb2pqr", "--ff=AMBER", "--keep-chain", "--whitespace", pdb_path.name, pqr_path.name], cwd=workdir)
    return pqr_path, log_path


def parse_pqr_atoms(pqr_path: Path) -> list[dict[str, object]]:
    atoms: list[dict[str, object]] = []
    for line in pqr_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            atom_name = line[12:16].strip()
            residue_name = line[17:20].strip().upper()
            chain_id = line[21:22].strip()
            residue_token = line[22:27].strip()
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
            radius = float(line[62:].strip())
        except ValueError:
            parts = line.split()
            if len(parts) < 10:
                continue
            atom_name = parts[2]
            residue_name = parts[3].upper()
            if len(parts) >= 11:
                chain_id = parts[4]
                residue_token = parts[5]
                x, y, z = map(float, parts[6:9])
            else:
                chain_id = ""
                residue_token = parts[4]
                x, y, z = map(float, parts[5:8])
            radius = float(parts[-1])

        match = LEADING_INT_PATTERN.search(residue_token)
        if not match:
            continue
        residue_number = int(match.group(0))
        atoms.append(
            {
                "atom_name": atom_name,
                "residue_match_key": f"{chain_id}:{residue_number}:{residue_name}",
                "x": x,
                "y": y,
                "z": z,
                "radius": radius,
            }
        )
    return atoms


def write_xyzr_from_pqr_atoms(atoms: list[dict[str, object]], xyzr_path: Path) -> None:
    with xyzr_path.open("w", encoding="utf-8") as handle:
        for atom in atoms:
            handle.write(
                f"{atom['x']:.4f} {atom['y']:.4f} {atom['z']:.4f} {atom['radius']:.4f}\n"
            )


def ensure_msms_outputs(workdir: Path, stem: str, atoms: list[dict[str, object]]) -> tuple[Path, Path, Path]:
    xyzr_path = workdir / f"{stem}.xyzr"
    vert_path = workdir / f"{stem}.vert"
    face_path = workdir / f"{stem}.face"
    area_path = workdir / f"{stem}_area.area"
    if not xyzr_path.exists() or xyzr_path.stat().st_size == 0:
        write_xyzr_from_pqr_atoms(atoms, xyzr_path)
    if not (vert_path.exists() and face_path.exists() and area_path.exists()):
        run_checked(["msms", "-if", xyzr_path.name, "-of", stem, "-af", f"{stem}_area"], cwd=workdir)
    return vert_path, face_path, area_path


def parse_area_file(area_path: Path, atoms: list[dict[str, object]]) -> dict[str, object]:
    ses_total = 0.0
    sas_total = 0.0
    by_residue: dict[str, dict[str, float]] = {}
    for line in area_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("Atom#"):
            continue
        parts = stripped.split()
        if len(parts) < 3:
            continue
        atom_index = int(parts[0])
        ses_value = float(parts[1])
        sas_value = float(parts[2])
        if atom_index >= len(atoms):
            continue
        residue_key = str(atoms[atom_index]["residue_match_key"])
        ses_total += ses_value
        sas_total += sas_value
        by_residue.setdefault(residue_key, {"ses": 0.0, "sas": 0.0})
        by_residue[residue_key]["ses"] += ses_value
        by_residue[residue_key]["sas"] += sas_value
    return {
        "ses_total": ses_total,
        "sas_total": sas_total,
        "by_residue": by_residue,
    }


def parse_vert_file(vert_path: Path, atoms: list[dict[str, object]]) -> list[dict[str, object]]:
    vertices: list[dict[str, object]] = []
    for line in vert_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.split()
        if len(parts) < 8:
            continue
        try:
            coords = [float(value) for value in parts[:3]]
            normal = [float(value) for value in parts[3:6]]
            atom_index = int(parts[-2])
        except ValueError:
            continue
        residue_key = None
        if 0 <= atom_index < len(atoms):
            residue_key = str(atoms[atom_index]["residue_match_key"])
        vertices.append(
            {
                "coord": np.asarray(coords, dtype=float),
                "normal": np.asarray(normal, dtype=float),
                "atom_index": atom_index,
                "residue_match_key": residue_key,
            }
        )
    return vertices


def compute_normal_dispersion(vertices: list[dict[str, object]], residue_keys: set[str] | None = None) -> float | None:
    filtered = [
        vertex["normal"]
        for vertex in vertices
        if residue_keys is None or vertex.get("residue_match_key") in residue_keys
    ]
    if not filtered:
        return None
    normals = np.asarray(filtered, dtype=float)
    norms = np.linalg.norm(normals, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    unit_normals = normals / norms
    mean_normal = np.mean(unit_normals, axis=0)
    return float(1.0 - np.linalg.norm(mean_normal))


def _surface_vertex_arrays(
    vertices: list[dict[str, object]],
    residue_keys: set[str] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    coords: list[np.ndarray] = []
    normals: list[np.ndarray] = []
    for vertex in vertices:
        if residue_keys is not None and vertex.get("residue_match_key") not in residue_keys:
            continue
        coord = np.asarray(vertex.get("coord"), dtype=float)
        normal = np.asarray(vertex.get("normal"), dtype=float)
        if coord.shape != (3,) or normal.shape != (3,):
            continue
        norm = float(np.linalg.norm(normal))
        if norm == 0.0:
            continue
        coords.append(coord)
        normals.append(normal / norm)

    if not coords:
        return np.empty((0, 3), dtype=float), np.empty((0, 3), dtype=float)
    return np.vstack(coords), np.vstack(normals)


def _one_way_surface_complementarity(
    source_coords: np.ndarray,
    source_normals: np.ndarray,
    target_coords: np.ndarray,
    target_normals: np.ndarray,
    *,
    distance_cutoff: float,
    distance_scale: float,
    chunk_size: int,
) -> float | None:
    if len(source_coords) == 0 or len(target_coords) == 0:
        return None

    cutoff_sq = distance_cutoff * distance_cutoff
    scale_sq = max(distance_scale * distance_scale, 1e-6)
    score_sum = 0.0
    score_count = 0

    for start in range(0, len(source_coords), chunk_size):
        source_chunk = source_coords[start : start + chunk_size]
        source_normal_chunk = source_normals[start : start + chunk_size]
        diff = source_chunk[:, None, :] - target_coords[None, :, :]
        sq = np.sum(diff * diff, axis=2)
        nearest_index = np.argmin(sq, axis=1)
        nearest_sq = sq[np.arange(len(source_chunk)), nearest_index]
        within_cutoff = nearest_sq <= cutoff_sq
        if not np.any(within_cutoff):
            continue

        matched_source_normals = source_normal_chunk[within_cutoff]
        matched_target_normals = target_normals[nearest_index[within_cutoff]]
        orientation = np.sum(matched_source_normals * matched_target_normals, axis=1)
        orientation_score = np.clip(-orientation, 0.0, 1.0)
        distance_score = np.exp(-nearest_sq[within_cutoff] / (2.0 * scale_sq))
        chunk_scores = orientation_score * distance_score
        score_sum += float(np.sum(chunk_scores))
        score_count += int(len(chunk_scores))

    if score_count == 0:
        return None
    return float(score_sum / score_count)


def compute_surface_complementarity(
    antigen_vertices: list[dict[str, object]],
    receptor_vertices: list[dict[str, object]],
    *,
    antigen_residue_keys: set[str] | None = None,
    receptor_residue_keys: set[str] | None = None,
    distance_cutoff: float = 3.0,
    distance_scale: float = 1.5,
    chunk_size: int = 1500,
) -> float | None:
    antigen_coords, antigen_normals = _surface_vertex_arrays(antigen_vertices, antigen_residue_keys)
    receptor_coords, receptor_normals = _surface_vertex_arrays(receptor_vertices, receptor_residue_keys)
    forward_score = _one_way_surface_complementarity(
        antigen_coords,
        antigen_normals,
        receptor_coords,
        receptor_normals,
        distance_cutoff=distance_cutoff,
        distance_scale=distance_scale,
        chunk_size=chunk_size,
    )
    reverse_score = _one_way_surface_complementarity(
        receptor_coords,
        receptor_normals,
        antigen_coords,
        antigen_normals,
        distance_cutoff=distance_cutoff,
        distance_scale=distance_scale,
        chunk_size=chunk_size,
    )
    available_scores = [score for score in (forward_score, reverse_score) if score is not None]
    if not available_scores:
        return None
    return float(sum(available_scores) / len(available_scores))


def sum_area_for_residues(area_info: dict[str, object], residue_keys: set[str], measure: str) -> float:
    total = 0.0
    by_residue = area_info["by_residue"]
    assert isinstance(by_residue, dict)
    for residue_key in residue_keys:
        residue_entry = by_residue.get(residue_key)
        if residue_entry:
            total += float(residue_entry.get(measure, 0.0))
    return total


def estimate_apbs_lengths(atoms: list[dict[str, object]]) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    if not atoms:
        return (40.0, 40.0, 40.0), (60.0, 60.0, 60.0)
    coords = np.asarray([[float(atom["x"]), float(atom["y"]), float(atom["z"])] for atom in atoms], dtype=float)
    span = coords.max(axis=0) - coords.min(axis=0)
    fglen = tuple(float(max(40.0, value + 20.0)) for value in span)
    cglen = tuple(float(value + 20.0) for value in fglen)
    return fglen, cglen


def write_apbs_input(
    pqr_file_name: str,
    input_path: Path,
    *,
    dx_stem: str,
    fglen: tuple[float, float, float],
    cglen: tuple[float, float, float],
) -> None:
    input_text = "\n".join(
        [
            "read",
            f"    mol pqr {pqr_file_name}",
            "end",
            "elec",
            "    mg-auto",
            "    dime 97 97 97",
            f"    cglen {cglen[0]:.4f} {cglen[1]:.4f} {cglen[2]:.4f}",
            f"    fglen {fglen[0]:.4f} {fglen[1]:.4f} {fglen[2]:.4f}",
            "    cgcent mol 1",
            "    fgcent mol 1",
            "    mol 1",
            "    lpbe",
            "    bcfl sdh",
            "    pdie 2.0000",
            "    sdie 78.5400",
            "    srfm smol",
            "    chgm spl2",
            "    sdens 10.00",
            "    srad 1.40",
            "    swin 0.30",
            "    temp 298.15",
            "    calcenergy total",
            "    calcforce no",
            f"    write pot dx {dx_stem}",
            "end",
            "print elecEnergy 1 end",
            "quit",
            "",
        ]
    )
    input_path.write_text(input_text, encoding="utf-8")


def write_apbs_coords_csv(coords: list[tuple[float, float, float]], output_path: Path) -> None:
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        for x, y, z in coords:
            writer.writerow([f"{x:.6f}", f"{y:.6f}", f"{z:.6f}"])


def parse_multivalue_output(output_path: Path) -> list[float]:
    values: list[float] = []
    for line in output_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        parts = stripped.split(",")
        if len(parts) < 4:
            continue
        try:
            values.append(float(parts[3]))
        except ValueError:
            continue
    return values


def ensure_apbs_dx_output(workdir: Path, pqr_path: Path, *, dx_stem: str) -> Path:
    dx_path = workdir / f"{dx_stem}.dx"
    if dx_path.exists() and dx_path.stat().st_size > 0:
        return dx_path

    input_path = workdir / f"{dx_stem}.in"
    pqr_atoms = parse_pqr_atoms(pqr_path)
    fglen, cglen = estimate_apbs_lengths(pqr_atoms)
    write_apbs_input(pqr_path.name, input_path, dx_stem=dx_stem, fglen=fglen, cglen=cglen)
    env = os.environ.copy()
    env["PATH"] = str(APBS_BIN_DIR) + os.pathsep + env.get("PATH", "")
    subprocess.run(
        [str(APBS_EXE), input_path.name],
        cwd=workdir,
        env=env,
        check=True,
        capture_output=True,
        text=False,
    )
    return dx_path


def ensure_multivalue_output(workdir: Path, coords_csv: Path, dx_path: Path, output_csv: Path) -> Path:
    if output_csv.exists() and output_csv.stat().st_size > 0:
        return output_csv
    subprocess.run(
        [str(APBS_MULTIVALUE_EXE), coords_csv.name, dx_path.name, output_csv.name],
        cwd=workdir,
        check=True,
        capture_output=True,
        text=False,
    )
    return output_csv
