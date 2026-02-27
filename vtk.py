import csv
import math
from collections import defaultdict
from typing import Dict, List, Tuple, Optional

# ============================================================
# 1) Géométrie
# ============================================================

def unit_vector_from_azm_dip(azm_deg: float, dip_deg: float, dip_positive_down: bool = False) -> Tuple[float, float, float]:
    """
    Repère: X=Easting, Y=Northing, Z=Elevation (positif vers le haut)
    azm: 0=N, 90=E (horaire)
    dip:
      - dip_positive_down=False : dip négatif = vers le bas (convention fréquente)
      - dip_positive_down=True  : dip positif = vers le bas
    """
    azm = math.radians(azm_deg)
    dip = math.radians(dip_deg if not dip_positive_down else -dip_deg)

    dx = math.cos(dip) * math.sin(azm)  # East
    dy = math.cos(dip) * math.cos(azm)  # North
    dz = math.sin(dip)                  # Up (négatif = down)
    return (dx, dy, dz)

def normalize(v: Tuple[float, float, float]) -> Tuple[float, float, float]:
    x, y, z = v
    n = math.sqrt(x*x + y*y + z*z)
    if n == 0:
        return (0.0, 0.0, 0.0)
    return (x/n, y/n, z/n)

def add(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
def mul(a, s): return (a[0] * s, a[1] * s, a[2] * s)

def build_trajectory_points(
    collar_xyz: Tuple[float, float, float],
    survey: List[Tuple[float, float, float]],  # (md, azm_deg, dip_deg)
    step: float = 1.0,
    dip_positive_down: bool = False
) -> List[Tuple[float, float, float, float]]:
    """
    Balanced Tangential (stable, sans dépendances).
    Retourne une liste (x,y,z,md) échantillonnée.
    """
    x0, y0, z0 = collar_xyz

    if not survey:
        return [(x0, y0, z0, 0.0)]

    survey = sorted(survey, key=lambda t: t[0])
    if survey[0][0] > 0:
        survey = [(0.0, survey[0][1], survey[0][2])] + survey

    pts = [(x0, y0, z0, 0.0)]
    cur_pos = (x0, y0, z0)
    cur_md = 0.0

    for i in range(len(survey) - 1):
        md1, az1, dip1 = survey[i]
        md2, az2, dip2 = survey[i + 1]

        # combler si nécessaire jusqu'à md1
        if md1 > cur_md:
            u = normalize(unit_vector_from_azm_dip(az1, dip1, dip_positive_down=dip_positive_down))
            delta = md1 - cur_md
            cur_pos = add(cur_pos, mul(u, delta))
            cur_md = md1
            pts.append((cur_pos[0], cur_pos[1], cur_pos[2], cur_md))

        seg_len = md2 - md1
        if seg_len <= 0:
            continue

        u1 = normalize(unit_vector_from_azm_dip(az1, dip1, dip_positive_down=dip_positive_down))
        u2 = normalize(unit_vector_from_azm_dip(az2, dip2, dip_positive_down=dip_positive_down))
        u_avg = normalize(add(u1, u2))
        if u_avg == (0.0, 0.0, 0.0):
            u_avg = u1

        # pas internes
        while cur_md + step < md2 - 1e-9:
            cur_pos = add(cur_pos, mul(u_avg, step))
            cur_md += step
            pts.append((cur_pos[0], cur_pos[1], cur_pos[2], cur_md))

        # point final exact md2
        dmd_final = md2 - cur_md
        if dmd_final > 1e-12:
            cur_pos = add(cur_pos, mul(u_avg, dmd_final))
            cur_md = md2
            pts.append((cur_pos[0], cur_pos[1], cur_pos[2], cur_md))

    return pts

# ============================================================
# 2) Attribution teneur : sentinelle (PAS de NaN)
# ============================================================

def assign_grade_to_points(
    points: List[Tuple[float, float, float, float]],
    intervals: List[Tuple[float, float, Optional[float]]],  # (m_de, m_a, teneur_or)
    default_value: float = -999.0
) -> List[float]:
    """
    Attribue une teneur à chaque point selon md ∈ [m_de, m_a)
    Toute valeur manquante => default_value (ex. -999)
    """
    intervals = sorted(intervals, key=lambda t: t[0])
    grades = [default_value] * len(points)

    j = 0
    for i, (_, _, _, md) in enumerate(points):
        while j < len(intervals) and intervals[j][1] <= md:
            j += 1
        if j < len(intervals):
            m_de, m_a, g = intervals[j]
            if m_de <= md < m_a:
                grades[i] = default_value if g is None else float(g)

    return grades

# ============================================================
# 3) Écriture VTK legacy POLYDATA (ASCII) compatible vtkPolyDataReader
#    - POINT_DATA scalars numériques uniquement
#    - CELL_DATA : hole_idx (int) uniquement
# ============================================================

def write_vtk_polydata_lines(
    out_path: str,
    points_xyz: List[Tuple[float, float, float]],
    lines: List[List[int]],
    point_fields_float: Dict[str, List[float]],
    cell_fields_int: Dict[str, List[int]],
):
    npts = len(points_xyz)

    for name, arr in point_fields_float.items():
        if len(arr) != npts:
            raise ValueError(f"POINT_DATA '{name}' size {len(arr)} != {npts}")

    ncells = len(lines)
    for name, arr in cell_fields_int.items():
        if len(arr) != ncells:
            raise ValueError(f"CELL_DATA '{name}' size {len(arr)} != {ncells}")

    lines_size = sum(1 + len(poly) for poly in lines)

    with open(out_path, "w", encoding="utf-8") as f:
        f.write("# vtk DataFile Version 3.0\n")
        f.write("Drillholes (lines)\n")
        f.write("ASCII\n")
        f.write("DATASET POLYDATA\n")

        # POINTS
        f.write(f"POINTS {npts} float\n")
        for x, y, z in points_xyz:
            f.write(f"{x:.6f} {y:.6f} {z:.6f}\n")

        # LINES
        f.write(f"LINES {ncells} {lines_size}\n")
        for poly in lines:
            f.write(str(len(poly)) + " " + " ".join(map(str, poly)) + "\n")

        # POINT_DATA
        f.write(f"\nPOINT_DATA {npts}\n")
        for name, arr in point_fields_float.items():
            f.write(f"SCALARS {name} float 1\n")
            f.write("LOOKUP_TABLE default\n")
            for v in arr:
                # IMPORTANT: toujours numérique (pas de 'nan')
                f.write(f"{float(v):.6f}\n")

        # CELL_DATA
        f.write(f"\nCELL_DATA {ncells}\n")
        for name, arr in cell_fields_int.items():
            f.write(f"SCALARS {name} int 1\n")
            f.write("LOOKUP_TABLE default\n")
            for v in arr:
                f.write(f"{int(v)}\n")

# ============================================================
# 4) Lecture CSV
# ============================================================

def read_collars(path: str) -> Dict[str, Tuple[float, float, float]]:
    d = {}
    with open(path, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f)
        for row in r:
            hid = row["forageid"]
            d[hid] = (float(row["x"]), float(row["y"]), float(row["z"]))
    return d

def read_survey(path: str) -> Dict[str, List[Tuple[float, float, float]]]:
    d = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f)
        for row in r:
            hid = row["forageid"]
            md = float(row["md"])
            azm = float(row["azm_deg"])
            dip = float(row["dip_deg"])
            d[hid].append((md, azm, dip))
    return d

def read_intervals(path: str) -> Dict[str, List[Tuple[float, float, Optional[float]]]]:
    d = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f)
        for row in r:
            hid = row["forageid"]
            m_de = float(row["m_de"])
            m_a  = float(row["m_a"])
            gtxt = row.get("teneur_or", "")
            g = None if gtxt in ("", "NULL", None) else float(gtxt)
            d[hid].append((m_de, m_a, g))
    return d

# ============================================================
# 5) Main : CSV -> VTK + mapping hole_idx -> forageid
# ============================================================

def export_drillholes_vtk(
    collars_csv: str,
    survey_csv: str,
    intervals_csv: str,
    out_vtk: str,
    out_hole_map_csv: str,
    step: float = 1.0,
    dip_positive_down: bool = False,
    missing_grade_value: float = -999.0
):
    collars = read_collars(collars_csv)
    survey = read_survey(survey_csv)
    intervals = read_intervals(intervals_csv)

    points_xyz: List[Tuple[float, float, float]] = []
    point_md: List[float] = []
    point_au: List[float] = []
    lines: List[List[int]] = []
    hole_idx: List[int] = []
    hole_ids: List[str] = []

    # index stable: tri par forageid
    for hid in sorted(collars.keys()):
        collar_xyz = collars[hid]
        surv = survey.get(hid, [])
        pts = build_trajectory_points(collar_xyz, surv, step=step, dip_positive_down=dip_positive_down)
        grades = assign_grade_to_points(pts, intervals.get(hid, []), default_value=missing_grade_value)

        start = len(points_xyz)
        poly = []
        for (x, y, z, md), au in zip(pts, grades):
            points_xyz.append((x, y, z))
            point_md.append(md)
            point_au.append(au)
            poly.append(start)
            start += 1

        lines.append(poly)
        hole_idx.append(len(hole_idx))
        hole_ids.append(hid)

    write_vtk_polydata_lines(
        out_path=out_vtk,
        points_xyz=points_xyz,
        lines=lines,
        point_fields_float={"md": point_md, "teneur_or": point_au},
        cell_fields_int={"hole_idx": hole_idx},
    )

    # mapping hole_idx -> forageid
    with open(out_hole_map_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["hole_idx", "forageid"])
        for i, hid in enumerate(hole_ids):
            w.writerow([i, hid])

# ============================================================
# 6) Exécution
# ============================================================

if __name__ == "__main__":
    chemin = r"d:\python\ouaga\outputs\vtk"
    export_drillholes_vtk(
        collars_csv=rf'{chemin}\collars.csv',
        survey_csv=rf'{chemin}\arpentage.csv',
        intervals_csv=rf'{chemin}\intervals.csv',
        out_vtk=rf'{chemin}\drillholes.vtk',
        out_hole_map_csv=rf'{chemin}\hole_map.csv',
        step=1.0,
        dip_positive_down=False,   # mettez True si pendage positif = descend
        missing_grade_value=-999.0 # valeur sentinelle compatible VTK legacy
    )
    print("OK: drillholes.vtk + hole_map.csv")


  
