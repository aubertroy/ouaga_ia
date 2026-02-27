#  (2.5) Pipeline complet avec TES variables (P, G, BBOX)

import sys
import os
from pathlib import Path
import pandas as pd
import numpy as np

chemin_librairie = os.path.abspath("d:/python/paquets")
sys.path.append(chemin_librairie)

import bd_paquets, variables_paquets, utils_paquets


# --- Ta BBOX issue de bbox.py ---
# xmin, xmax = 382804.0, 383293.0
# ymin, ymax = 1301665.0, 1301956.674155536
# zmin, zmax = 572.0808000656106, 642.6169777784405

labase = variables_paquets.bd_wsl2
engine = bd_paquets.engine_pscop(base=labase) 

bd_paquets.verif_bd_engine(engine, base = labase)
df_raw = bd_paquets.psycop_sql(engine , variables_paquets.sql_vti)

points = utils_paquets.creer_points(df_raw)

df = pd.DataFrame(points)
df = df.rename(columns={"teneur_or": "grade"})
df = df[["x", "y", "z", "grade"]].dropna()

P = df[["x", "y", "z"]].values.astype(float)
G = df["grade"].values.astype(float)

DX = DY = DZ = 2.5
IDW_POWER = 2.0
K = 12  # MAX_NEIGHBORS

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

bbox0 = BBOX

bbox = utils_paquets.pad_bbox(xmin, xmax, ymin, ymax, zmin, zmax, DX, DY, DZ)

C, origin, spacing, dims_cells = utils_paquets.grid_centers_from_bbox(bbox, DX, DY, DZ)
print("dims_cells (nx,ny,nz) =", dims_cells, " total cells =", np.prod(dims_cells))

# 1) "OK" (ou fallback) sur la grille
grade_ok, kvar_ok = utils_paquets.ok_predict(P, G, C)

# 2) "ML" de base = IDW (remplace plus tard par ton vrai modèle ML)
grade_ml = utils_paquets.idw_predict(P, G, C, k=K, p=IDW_POWER)

# 3) DeepKriging : entraîner sur points (pas sur cellules)
ok_on_samples, kvar_on_samples = utils_paquets.ok_predict(P, G, P)  # prédire OK aux positions d'échantillons
dk_model = utils_paquets.train_deepkriging(P, G, ok_on_samples, kvar_on_samples)


grade_dk =np.full(np.prod(dims_cells), np.nan, dtype=np.float32)
grade_dk = utils_paquets.predict_deepkriging(dk_model, C, grade_ok, kvar_ok)
utils_paquets.stats("grade_dk", grade_dk)
utils_paquets.stats("kvar_ok", kvar_ok)
utils_paquets.stats("ok", ok_on_samples)


# 4) Erreurs cellule par cellule
err_ml_ok = grade_ml - grade_ok
err_dk_ok = grade_dk - grade_ok

# 5) Export VTI unique (même grille)
out_vti = variables_paquets.comparaison
utils_paquets.write_vti_celldata(
    out_vti, origin, spacing, dims_cells,
    {
        "grade_ok": grade_ok,
        "kvar_ok": kvar_ok,
        "grade_ml": grade_ml,
        "grade_dk": grade_dk,
        "err_ml_ok": err_ml_ok,
        "err_dk_ok": err_dk_ok,
        "abs_err_ml_ok": np.abs(err_ml_ok),
        "abs_err_dk_ok": np.abs(err_dk_ok),
    }
)
print("Wrote:", out_vti)


bd_paquets.engine_close(engine)