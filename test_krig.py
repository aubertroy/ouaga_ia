import sys
import os
import numpy as np
import pandas as pd
from pathlib import Path
from voxel_krig2 import *

chemin_librairie = os.path.abspath("d:/python/paquets")
sys.path.append(chemin_librairie)

import bd_paquets, variables_paquets, utils_paquets
print(bd_paquets.__file__) # Vérifiez le chemin affiché

base_donnees = variables_paquets.bd_wsl2
engine = bd_paquets.engine_pscop(base = base_donnees)
bd_paquets.verif_bd_engine(engine, base=base_donnees)

df_raw = bd_paquets.psycop_sql(engine, variables_paquets.sql_vti)
points = utils_paquets.creer_points(df_raw)
xs, ys, zs, P, G  = utils_paquets.creer_point_grade_centre_cellule(points)
print("P type:", type(P))
print("P shape:", getattr(P, "shape", None))
print("G shape:", getattr(G, "shape", None))
print("P dtype:", getattr(P, "dtype", None))
print("P first rows:", P[:5])
V_krig, KVar = fill_voxels_with_kriging (P, G, xs, ys, zs,
                            max_neighbors=12,nugget=0.05, sill=1.0, rang=50.0,
                            return_variance=True)

DX = DY = DZ = 2.5 # taille du voxel en mètres

origin = (xs[0] - DX/2, ys[0] - DY/2, zs[0] - DZ/2)
spacing = (DX, DY, DZ)

utils_paquets.write_vti(
    variables_paquets.chemin_vti,
    V_krig,
    origin=origin,
    spacing=spacing,
    # field_name="GRADE_OK"
    field_name="KVAR_OK"
)

print(np.min(KVar), np.max(KVar))


bd_paquets.engine_close(engine)


