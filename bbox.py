import sys
import os
from pathlib import Path
import pandas as pd


chemin_librairie = os.path.abspath("d:/python/paquets")
sys.path.append(chemin_librairie)


import bd_paquets, variables_paquets, utils_paquets
labase = variables_paquets.bd_wsl2
engine = bd_paquets.engine_pscop(base=labase) 

bd_paquets.verif_bd_engine(engine, base = labase)

df_raw = bd_paquets.psycop_sql(engine , variables_paquets.sql_vti)

# POINTS_CSV = "points_3d.csv"   # x,y,z,grade
# df = pd.read_csv(POINTS_CSV)

points = utils_paquets.creer_points(df_raw)

df = pd.DataFrame(points)
df = df.rename(columns={"teneur_or": "grade"})
df = df[["x", "y", "z", "grade"]].dropna()

P = df[["x", "y", "z"]].values.astype(float)
# G = df["grade"].values.astype(float)

# DX = DY = DZ = 2.5
# IDW_POWER = 2.0
# K = 12  # MAX_NEIGHBORS

# --------------------------------------------------
# Grille voxel
# --------------------------------------------------
# DX = DY = DZ = 2.5 # taille du voxel en mètres
BBOX = None

if BBOX is None:
    xmin, ymin, zmin = P.min(axis=0)
    xmax, ymax, zmax = P.max(axis=0)
else:
    xmin, xmax, ymin, ymax, zmin, zmax = BBOX

print (f"BBOX: xmin={xmin}, xmax={xmax}, ymin={ymin}, ymax={ymax}, zmin={zmin}, zmax={zmax}")

bd_paquets.engine_close(engine)