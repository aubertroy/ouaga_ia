import math
import os
from dataclasses import dataclass
import sys
from typing import Optional, Tuple

import numpy as np
import pandas as pd

import psycopg2
from psycopg2 import sql

try:
    # Très rapide et standard pour ce cas
    from scipy.spatial import cKDTree as KDTree
except ImportError as e:
    raise ImportError("scipy est requis (scipy.spatial.cKDTree). Installez: pip install scipy") from e


# -----------------------------
# Paramètres
# -----------------------------
INPUT_CSV = "forages_template.csv"   # colonnes attendues: m_de,m_a,teneur_or,direction,pendage,utm_east,utm_north,utm_rl
OUTPUT_DIR = "outputs"

PADDING = 10.0
DX, DY, DZ = 3.0, 3.0, 3.0

Z_IS_DEPTH = False                  # False: utm_rl = elevation (RL). True: utm_rl = profondeur (+ vers le bas)
GLOBAL_DENSITY_T_PER_M3 = 2.70

# Domaine (enveloppe)
CUTOFF_DOMAIN = 2.0                 # cutoff de domaine (souvent < cutoff économique)
RDOM = 20.0                         # rayon d’enveloppe (m)

# Slice pour diagnostic (facultatif)
SLICE_MODE = "band"                 # "band" ou "level"
SLICE_Z_MIN = 620.0                 # IMPORTANT: chez vous RL ~ 600+, pas 100–120
SLICE_Z_MAX = 640.0

# Déduplication (vos données ont beaucoup de doublons)
DEDUP_KEYS = ["forageid", "echnid", "m_de", "m_a"]

#datase 
host="192.168.187.80"
database="ouaga"
user="charles"
password="stereo"
table_name="public.lefa_selection"
column_name="jeux"
primary_key="id2"


# -----------------------------
# Connexion base de données
# -----------------------------

def connect_db():

    try:
            # Connexion à la base de données
            print(f"Connexion à la base de données {database}...")
            conn = psycopg2.connect(
                host=host,
                database=database,
                user=user,
                password=password
            )
            cursor = conn.cursor()
            print("Connexion réussie.")
            return conn, cursor
    except Exception as e:
            print(f"Erreur de connexion à la base de données: {e}")
            sys.exit(1) 

def verif_db(conn, cursor):
    sql_query = f'''
          select m_de, m_a, teneur_or, direction, pendage, 
          utm_east, utm_north, utm_rl 
          from {table_name} 
          where forageid = 'SK10_6'
          and echnid = 'SK10_6_2'
          '''
    cursor.execute(sql_query)
    results = cursor.fetchall()
    print (results[0][5])
    
def lit_forages ():
    conn, cursor= connect_db()
    sql_query = f'''
          select m_de, m_a, teneur_or, direction, pendage, 
          utm_east, utm_north, utm_rl 
          from {table_name} 
         '''
    cursor.execute(sql_query)
    results = cursor.fetchall()
    # Conversion en DataFrame pandas
    df = pd.DataFrame(results, columns=[
        "m_de", "m_a", "teneur_or", "direction", "pendage",
        "utm_east", "utm_north", "utm_rl"
    ])
    print (df.head())
    return df    


# -----------------------------
# Géométrie forage -> point 3D
# -----------------------------
def calculate_coordinates(easting: float, northing: float, rl: float,
                          azimuth_deg: float, dip_deg: float, distance: float,
                          z_is_depth: bool) -> Tuple[float, float, float]:
    """
    Convention:
      - azimuth_deg: 0=N, 90=E (sens horaire)
      - dip_deg: négatif vers le bas (ex: -90 vertical descendant)
      - distance: mesurée le long du forage, à partir du collet

    Si z_is_depth=True : rl est profondeur positive vers le bas (rare chez vous)
    Si z_is_depth=False: rl est elevation (RL) positive vers le haut (cas standard)
    """
    azimuth_rad = math.radians(float(azimuth_deg))
    dip_rad = math.radians(float(dip_deg))

    # projection horizontale
    delta_easting = distance * math.cos(dip_rad) * math.sin(azimuth_rad)
    delta_northing = distance * math.cos(dip_rad) * math.cos(azimuth_rad)

    # verticale
    delta_z = distance * math.sin(dip_rad)  # négatif si dip est négatif

    x = float(easting) + delta_easting
    y = float(northing) + delta_northing

    if z_is_depth:
        # profondeur positive vers le bas => on "augmente" la profondeur si delta_z est négatif ? (convention variable)
        # Ici, on force profondeur = rl - delta_z (car delta_z est négatif vers le bas)
        z = float(rl) - delta_z
    else:
        # RL positive vers le haut : delta_z négatif vers le bas => RL diminue
        z = float(rl) + delta_z

    return x, y, z


# -----------------------------
# Pipeline
# -----------------------------
@dataclass
class VoxelGrid:
    origin: Tuple[float, float, float]
    shape: Tuple[int, int, int]       # nx, ny, nz
    dx: float
    dy: float
    dz: float
    centers: np.ndarray               # (N,3) centres voxel
    ijk: np.ndarray                   # (N,3) indices i,j,k


#def load_and_prepare_samples(csv_path: str) -> pd.DataFrame:
#    df = pd.read_csv(csv_path)
def load_and_prepare_samples():
    df = lit_forages()
    print (df.head())
    
    # Normalisation types (vos m_de/m_a/teneur_or sont parfois en string)
    for col in ["m_de", "m_a", "teneur_or", "direction", "pendage", "utm_east", "utm_north", "utm_rl"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    

    # Déduplication
    # existing = [c for c in DEDUP_KEYS if c in df.columns]
    # if existing:
    #     df = df.drop_duplicates(subset=existing).copy()

    # Midpoint le long du forage
    df["d_mid"] = 0.5 * (df["m_de"] + df["m_a"])
    

    # Coordonnées 3D au midpoint
    coords = []
    for r in df.itertuples(index=False):
        x, y, z = calculate_coordinates(
            easting=getattr(r, "utm_east"),
            northing=getattr(r, "utm_north"),
            rl=getattr(r, "utm_rl"),
            azimuth_deg=getattr(r, "direction"),
            dip_deg=getattr(r, "pendage"),
            distance=getattr(r, "d_mid"),
            z_is_depth=Z_IS_DEPTH,
        )
        coords.append((x, y, z))

    coords = np.array(coords, dtype=float)
    df["x"] = coords[:, 0]
    df["y"] = coords[:, 1]
    df["z"] = coords[:, 2]

    # Nettoyage lignes invalides
    df = df.dropna(subset=["x", "y", "z", "teneur_or"]).copy()

    return df


def build_voxel_grid(df: pd.DataFrame, padding: float, dx: float, dy: float, dz: float) -> VoxelGrid:
    xmin, xmax = df["x"].min() - padding, df["x"].max() + padding
    ymin, ymax = df["y"].min() - padding, df["y"].max() + padding
    zmin, zmax = df["z"].min() - padding, df["z"].max() + padding

    nx = int(math.ceil((xmax - xmin) / dx))
    ny = int(math.ceil((ymax - ymin) / dy))
    nz = int(math.ceil((zmax - zmin) / dz))

    # centres voxel
    xs = xmin + (np.arange(nx) + 0.5) * dx
    ys = ymin + (np.arange(ny) + 0.5) * dy
    zs = zmin + (np.arange(nz) + 0.5) * dz

    # Mesh -> liste de centres
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    centers = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    # indices i,j,k correspondants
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
    Domaine Option A : un voxel est 'dans le domaine' si dist(voxel, nearest ore_point) <= rdom
    Retourne:
      - in_domain (bool)
      - dist_to_ore (float)
    """
    if ore_points.shape[0] == 0:
        in_domain = np.zeros((vox_centers.shape[0],), dtype=bool)
        dist = np.full((vox_centers.shape[0],), np.inf, dtype=float)
        return in_domain, dist

    tree = KDTree(ore_points)
    dist, _ = tree.query(vox_centers, k=1, workers=-1)
    in_domain = dist <= float(rdom)
    return in_domain, dist


def slice_filter(vox_centers: np.ndarray, mode: str, zmin: float, zmax: float) -> np.ndarray:
    z = vox_centers[:, 2]
    if mode == "band":
        return (z >= zmin) & (z <= zmax)
    elif mode == "level":
        # niveau le plus proche
        return np.isclose(z, zmin, atol=1e-9)
    else:
        raise ValueError("SLICE_MODE doit être 'band' ou 'level'")


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # df = load_and_prepare_samples(INPUT_CSV)
    df = load_and_prepare_samples()
    # 1) Points minéralisés servant à construire l’enveloppe
    df_ore = df[df["teneur_or"] >= CUTOFF_DOMAIN].copy()
    ore_points = df_ore[["x", "y", "z"]].to_numpy(dtype=float)

    # 2) Grille voxel
    grid = build_voxel_grid(df=df, padding=PADDING, dx=DX, dy=DY, dz=DZ)

    # 3) Masque du domaine (hard boundary)
    in_domain, dist_to_ore = compute_domain_mask(grid.centers, ore_points, RDOM)

    # Export minimal : un CSV de voxels (centres) avec masque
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

    # Diagnostic slice (facultatif mais très utile pour visualiser “intersections vs enveloppe”)
    s_mask = slice_filter(grid.centers, SLICE_MODE, SLICE_Z_MIN, SLICE_Z_MAX)
    vox_slice = vox[s_mask].copy()

    # Sauvegardes
    vox_path = os.path.join(OUTPUT_DIR, "voxels_domain_mask.csv")
    vox.to_csv(vox_path, index=False)

    slice_path = os.path.join(OUTPUT_DIR, "voxels_domain_mask_slice.csv")
    vox_slice.to_csv(slice_path, index=False)

    ore_path = os.path.join(OUTPUT_DIR, "ore_points_domain.csv")
    # df_ore[["forageid", "echnid", "m_de", "m_a", "teneur_or", "x", "y", "z"]].to_csv(ore_path, index=False)


    # Petit résumé
    n_vox = len(vox)
    n_in = int(vox["in_domain"].sum())
    print("Samples total:", len(df))
    print("Ore points (domain):", len(df_ore), f"(cutoff_domain={CUTOFF_DOMAIN})")
    print("Grid shape (nx,ny,nz):", grid.shape, "=> total voxels:", n_vox)
    print("In-domain voxels:", n_in, f"({100.0*n_in/max(1,n_vox):.2f}%)")
    print("Wrote:", vox_path)
    print("Wrote:", slice_path)
    print("Wrote:", ore_path)


if __name__ == "__main__":
    main()
