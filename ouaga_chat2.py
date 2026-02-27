"""
Voxeliser + visualiser un gisement (points d'échantillons) en 3D
- Source: PostgreSQL (table lefa_selection)
- Sorties:
  outputs/voxels_domain_mask.csv
  outputs/voxels_domain_mask_slice.csv
  outputs/ore_points_domain.csv
  outputs/voxels_domain.vti   (ParaView)
- Visualisation interactive (PyVista) optionnelle

Pré-requis:
  pip install numpy pandas psycopg2-binary scipy pyvista vtk

IMPORTANT (cas de données comme vos extraits):
  Vos champs utm_east/utm_north/utm_rl semblent souvent constants par intervalle (doublons).
  On vous donne 2 modes:
    MODE_COORDS = "direct"  -> on prend utm_* comme coordonnées déjà positionnées
    MODE_COORDS = "collar"  -> on suppose utm_* = collet et on reconstruit (x,y,z) via direction/pendage + distance
  Commencez par "direct". Si la géométrie est incohérente, testez "collar".
"""

import os
import sys
import math
from dataclasses import dataclass
from typing import Tuple, Optional
from sqlalchemy import create_engine

import numpy as np
import pandas as pd
import psycopg2

from scipy.spatial import cKDTree as KDTree


# -----------------------------
# Paramètres généraux
# -----------------------------
OUTPUT_DIR = "outputs"

PADDING = 10.0
DX, DY, DZ = 3.0, 3.0, 3.0

# "direct" = utm_east/utm_north/utm_rl sont déjà les coords 3D du point/segment
# "collar" = utm_* est le collet, on calcule les coords le long du forage
MODE_COORDS = "direct"  # "direct" ou "collar"

# RL: elevation (RL) -> z augmente vers le haut (standard)
# Depth -> z augmente vers le bas
Z_IS_DEPTH = False

# Domaine / enveloppe
CUTOFF_DOMAIN = 2.0   # cutoff pour définir les "ore points" servant au domaine
RDOM = 20.0           # rayon enveloppe (m): voxel in_domain si dist <= RDOM

# Slice diagnostic
SLICE_MODE = "band"   # "band" ou "level"
SLICE_Z_MIN = 620.0
SLICE_Z_MAX = 640.0

# Déduplication (très utile avec vos doublons)
DEDUP_KEYS = ["forageid", "echnid", "m_de", "m_a", "teneur_or", "utm_east", "utm_north", "utm_rl"]

# -----------------------------
# Connexion DB (remplacez par variables d'env si possible)
# -----------------------------
DB_HOST = "192.168.187.80"
DB_NAME = "ouaga"
DB_USER = "charles"
DB_PASSWORD = "stereo"
TABLE_NAME = "public.lefa_selection"


# -----------------------------
# Géométrie forage -> point 3D (mode collar)
# -----------------------------
def calculate_coordinates(
    easting: float,
    northing: float,
    rl: float,
    azimuth_deg: float,
    dip_deg: float,
    distance: float,
    z_is_depth: bool,
) -> Tuple[float, float, float]:
    """
    Convention:
      - azimuth_deg: 0=N, 90=E (sens horaire)
      - dip_deg: négatif vers le bas (ex: -90 vertical descendant)
      - distance: mesurée le long du forage, à partir du collet

    Si z_is_depth=False: rl est elevation (RL) positive vers le haut
    Si z_is_depth=True : rl est profondeur positive vers le bas
    """
    azimuth_rad = math.radians(float(azimuth_deg))
    dip_rad = math.radians(float(dip_deg))

    # projection horizontale
    delta_e = distance * math.cos(dip_rad) * math.sin(azimuth_rad)
    delta_n = distance * math.cos(dip_rad) * math.cos(azimuth_rad)

    # verticale: sin(dip) négatif si dip négatif
    delta_z = distance * math.sin(dip_rad)

    x = float(easting) + delta_e
    y = float(northing) + delta_n

    if z_is_depth:
        # profondeur positive vers le bas
        z = float(rl) - delta_z
    else:
        # RL positive vers le haut
        z = float(rl) + delta_z

    return x, y, z


# -----------------------------
# Voxel grid
# -----------------------------
@dataclass
class VoxelGrid:
    origin: Tuple[float, float, float]
    shape: Tuple[int, int, int]       # nx, ny, nz
    dx: float
    dy: float
    dz: float
    centers: np.ndarray               # (N,3)
    ijk: np.ndarray                   # (N,3)


def build_voxel_grid(df: pd.DataFrame, padding: float, dx: float, dy: float, dz: float) -> VoxelGrid:
    xmin, xmax = df["x"].min() - padding, df["x"].max() + padding
    ymin, ymax = df["y"].min() - padding, df["y"].max() + padding
    zmin, zmax = df["z"].min() - padding, df["z"].max() + padding

    nx = int(math.ceil((xmax - xmin) / dx))
    ny = int(math.ceil((ymax - ymin) / dy))
    nz = int(math.ceil((zmax - zmin) / dz))

    xs = xmin + (np.arange(nx) + 0.5) * dx
    ys = ymin + (np.arange(ny) + 0.5) * dy
    zs = zmin + (np.arange(nz) + 0.5) * dz

    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    centers = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    I, J, K = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    ijk = np.column_stack([I.ravel(), J.ravel(), K.ravel()])

    return VoxelGrid(
        origin=(xmin, ymin, zmin),
        shape=(nx, ny, nz),
        dx=dx, dy=dy, dz=dz,
        centers=centers,
        ijk=ijk,
    )


def compute_domain_mask(vox_centers: np.ndarray, ore_points: np.ndarray, rdom: float) -> Tuple[np.ndarray, np.ndarray]:
    """
    Domaine: voxel in_domain si dist(voxel, nearest ore_point) <= rdom
    Retourne:
      - in_domain (bool)
      - dist_to_ore (float)
    """
    if ore_points.shape[0] == 0:
        return np.zeros((vox_centers.shape[0],), dtype=bool), np.full((vox_centers.shape[0],), np.inf, dtype=float)

    tree = KDTree(ore_points)
    dist, _ = tree.query(vox_centers, k=1, workers=-1)
    return dist <= float(rdom), dist


def slice_filter(vox_centers: np.ndarray, mode: str, zmin: float, zmax: float) -> np.ndarray:
    z = vox_centers[:, 2]
    if mode == "band":
        return (z >= zmin) & (z <= zmax)
    if mode == "level":
        return np.isclose(z, zmin, atol=1e-9)
    raise ValueError("SLICE_MODE doit être 'band' ou 'level'")


# -----------------------------
# DB -> DataFrame
# -----------------------------
def connect_db():
    try:
        conn = psycopg2.connect(
            host=DB_HOST,
            database=DB_NAME,
            user=DB_USER,
            password=DB_PASSWORD,
        )
        return conn
    except Exception as e:
        print(f"Erreur de connexion DB: {e}")
        sys.exit(1)




def load_samples_from_db() -> pd.DataFrame:
    # postgresql+psycopg2 nécessite psycopg2-binary (vous l’avez déjà)
    uri = f"postgresql+psycopg2://{DB_USER}:{DB_PASSWORD}@{DB_HOST}/{DB_NAME}"
    engine = create_engine(uri)

    q = f"""
        select
            forageid, echnid,
            m_de, m_a, teneur_or, direction, pendage,
            utm_east, utm_north, utm_rl
        from {TABLE_NAME}
        where m_de is not null and m_a is not null
    """
    return pd.read_sql_query(q, engine)



# -----------------------------
# Préparation des points
# -----------------------------
def prepare_samples(df: pd.DataFrame) -> pd.DataFrame:
    # Types numériques
    num_cols = ["m_de", "m_a", "teneur_or", "direction", "pendage", "utm_east", "utm_north", "utm_rl"]
    for c in num_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    # Déduplication (fortement recommandée avec vos données)
    df = df.drop_duplicates(subset=[c for c in DEDUP_KEYS if c in df.columns]).copy()

    # Midpoint (pour le mode collar)
    df["d_mid"] = 0.5 * (df["m_de"] + df["m_a"])

    # Coordonnées 3D
    if MODE_COORDS == "direct":
        # On considère utm_* déjà positionnés
        df["x"] = df["utm_east"]
        df["y"] = df["utm_north"]
        df["z"] = df["utm_rl"]
    elif MODE_COORDS == "collar":
        # On reconstruit le long du forage
        coords = []
        for r in df.itertuples(index=False):
            coords.append(
                calculate_coordinates(
                    easting=getattr(r, "utm_east"),
                    northing=getattr(r, "utm_north"),
                    rl=getattr(r, "utm_rl"),
                    azimuth_deg=getattr(r, "direction"),
                    dip_deg=getattr(r, "pendage"),
                    distance=getattr(r, "d_mid"),
                    z_is_depth=Z_IS_DEPTH,
                )
            )
        coords = np.array(coords, dtype=float)
        df["x"], df["y"], df["z"] = coords[:, 0], coords[:, 1], coords[:, 2]
    else:
        raise ValueError("MODE_COORDS doit être 'direct' ou 'collar'")

    # Nettoyage
    df = df.dropna(subset=["x", "y", "z", "teneur_or"]).copy()
    return df


# -----------------------------
# Export ParaView (VTI)
# -----------------------------
def export_vti(grid: VoxelGrid, in_domain: np.ndarray, dist_to_ore: np.ndarray, out_path: str) -> None:
    try:
        import pyvista as pv
    except Exception as e:
        raise ImportError("pyvista + vtk requis pour exporter .vti. Installez: pip install pyvista vtk") from e

    nx, ny, nz = grid.shape          # nb de cellules/voxels
    print("Cells expected:", nx*ny*nz, "in_domain:", len(in_domain), "dist:", len(dist_to_ore))
    ox, oy, oz = grid.origin

    img = pv.ImageData()

    # dimensions = nombre de POINTS, pas de cellules
    img.dimensions = (nx + 1, ny + 1, nz + 1)

    img.spacing = (grid.dx, grid.dy, grid.dz)

    # origin = coin inférieur (points). Ici vous avez origin = (xmin,ymin,zmin) des centres -10?
    # Dans votre code, origin est déjà (xmin,ymin,zmin) pour la grille; c'est cohérent pour ImageData.
    img.origin = (ox, oy, oz)

    # Cell data: longueur nx*ny*nz
    expected = nx * ny * nz
    if len(in_domain) != expected:
        raise ValueError(f"in_domain longueur {len(in_domain)} != attendu {expected}")
    if len(dist_to_ore) != expected:
        raise ValueError(f"dist_to_ore longueur {len(dist_to_ore)} != attendu {expected}")

    img.cell_data["in_domain"] = in_domain.astype(np.uint8)
    img.cell_data["dist_to_ore"] = dist_to_ore.astype(np.float32)

    img.save(out_path)



# -----------------------------
# Visualisation interactive (option)
# -----------------------------
def preview_pyvista(vox_csv: str, ore_csv: str, dx: float, dy: float, dz: float) -> None:
    import pyvista as pv

    vox = pd.read_csv(vox_csv)
    v = vox[vox["in_domain"] == 1].copy()

    # Pour éviter l'explosion RAM, on peut sous-échantillonner si nécessaire
    # v = v.sample(frac=0.2, random_state=1)

    pts = v[["x", "y", "z"]].to_numpy(dtype=float)
    cloud = pv.PolyData(pts)
    cloud["dist_to_ore"] = v["dist_to_ore"].to_numpy(dtype=float)

    cube = pv.Cube(center=(0, 0, 0), x_length=dx, y_length=dy, z_length=dz)
    cubes = cloud.glyph(geom=cube, scale=False, orient=False)

    p = pv.Plotter()
    p.add_mesh(cubes, scalars="dist_to_ore", opacity=0.35, show_scalar_bar=True)

    if os.path.exists(ore_csv):
        ore = pd.read_csv(ore_csv)
        ore_pts = ore[["x", "y", "z"]].to_numpy(dtype=float)
        ore_cloud = pv.PolyData(ore_pts)
        p.add_mesh(ore_cloud, point_size=10, render_points_as_spheres=True)

    p.add_axes()
    p.show()


# -----------------------------
# Main
# -----------------------------
def main(preview: bool = False) -> None:
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # 1) Charger données
    df_raw = load_samples_from_db()
    df = prepare_samples(df_raw)

    # 2) Points minéralisés pour domaine
    df_ore = df[df["teneur_or"] >= CUTOFF_DOMAIN].copy()
    ore_points = df_ore[["x", "y", "z"]].to_numpy(dtype=float)

    # 3) Grille voxel
    grid = build_voxel_grid(df=df, padding=PADDING, dx=DX, dy=DY, dz=DZ)

    # 4) Masque domaine
    in_domain, dist_to_ore = compute_domain_mask(grid.centers, ore_points, RDOM)

    # 5) Export CSV voxels
    vox = pd.DataFrame({
        "i": grid.ijk[:, 0],
        "j": grid.ijk[:, 1],
        "k": grid.ijk[:, 2],
        "x": grid.centers[:, 0],
        "y": grid.centers[:, 1],
        "z": grid.centers[:, 2],
        "in_domain": in_domain.astype(int),
        "dist_to_ore": dist_to_ore,
    })

    vox_path = os.path.join(OUTPUT_DIR, "voxels_domain_mask.csv")
    vox.to_csv(vox_path, index=False)

    # 6) Slice diagnostic
    s_mask = slice_filter(grid.centers, SLICE_MODE, SLICE_Z_MIN, SLICE_Z_MAX)
    vox_slice = vox[s_mask].copy()

    slice_path = os.path.join(OUTPUT_DIR, "voxels_domain_mask_slice.csv")
    vox_slice.to_csv(slice_path, index=False)

    # 7) Export ore points
    ore_path = os.path.join(OUTPUT_DIR, "ore_points_domain.csv")
    df_ore[["forageid", "echnid", "m_de", "m_a", "teneur_or", "x", "y", "z"]].to_csv(ore_path, index=False)

    # 8) Export ParaView
    vti_path = os.path.join(OUTPUT_DIR, "voxels_domain.vti")
    try:
        export_vti(grid, in_domain, dist_to_ore, vti_path)
        vti_status = f"Wrote: {vti_path}"
    except Exception as e:
        vti_status = f"VTI non exporté (pyvista/vtk manquant ou erreur): {e}"

    # 9) Résumé
    n_vox = len(vox)
    n_in = int(vox["in_domain"].sum())
    print("MODE_COORDS:", MODE_COORDS)
    print("Samples total:", len(df))
    print("Ore points (domain):", len(df_ore), f"(cutoff_domain={CUTOFF_DOMAIN})")
    print("Grid shape (nx,ny,nz):", grid.shape, "=> total voxels:", n_vox)
    print("In-domain voxels:", n_in, f"({100.0*n_in/max(1,n_vox):.2f}%)")
    print("Wrote:", vox_path)
    print("Wrote:", slice_path)
    print("Wrote:", ore_path)
    print(vti_status)

    # 10) Preview 3D
    if preview:
        preview_pyvista(vox_path, ore_path, DX, DY, DZ)


if __name__ == "__main__":
    # Mettre True pour lancer une fenêtre 3D interactive
    main(preview=True)
