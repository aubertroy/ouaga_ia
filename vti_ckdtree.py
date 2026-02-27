import numpy as np
import pandas as pd
import math
from utils import lecture_pscop, creer_points
from variables import sql_vti, BBOX, chemin_vti
from scipy.spatial import cKDTree

# ... votre chargement df -> P, G inchangé ...
# --------------------------------------------------
# Charger les points (CSV: x,y,z,grade)
# --------------------------------------------------

df_raw = lecture_pscop(sql_vti)

# POINTS_CSV = "points_3d.csv"   # x,y,z,grade
# df = pd.read_csv(POINTS_CSV)

points = creer_points(df_raw)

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
DX = DY = DZ = 2.5 # taille du voxel en mètres

if BBOX is None:
    xmin, ymin, zmin = P.min(axis=0)
    xmax, ymax, zmax = P.max(axis=0)
else:
    xmin, xmax, ymin, ymax, zmin, zmax = BBOX

nx = int(math.ceil((xmax - xmin) / DX))
ny = int(math.ceil((ymax - ymin) / DY))
nz = int(math.ceil((zmax - zmin) / DZ))

# Centres des voxels
xs = xmin + DX * (0.5 + np.arange(nx))
ys = ymin + DY * (0.5 + np.arange(ny))
zs = zmin + DZ * (0.5 + np.arange(nz))


# BBOX / nx ny nz / xs ys zs inchangé
# Attention: WholeExtent VTK: voir note plus bas (pas critique pour ParaView, mais à corriger)

# Centres des voxels en 3D, sans boucles
X, Y, Z = np.meshgrid(xs, ys, zs, indexing="xy")  # shapes: (ny, nx, nz)
centers = np.column_stack([X.ravel(order="C"), Y.ravel(order="C"), Z.ravel(order="C")]).astype(np.float64)

# KDTree sur points d’échantillonnage
tree = cKDTree(P)

def idw_kdtree(tree, centers, G, k=12, power=2.0, chunk_size=200_000):
    """
    Retourne un vecteur (len=nb_voxels) des teneurs IDW aux centres.
    Traitement par blocs pour contrôler RAM.
    """
    n = centers.shape[0]
    out = np.empty(n, dtype=np.float32)

    for start in range(0, n, chunk_size):
        end = min(start + chunk_size, n)
        C = centers[start:end]

        # distances: (m, k), idx: (m, k)
        d, idx = tree.query(C, k=k, workers=-1)

        # Cas k=1 -> forcer 2D
        if k == 1:
            d = d[:, None]
            idx = idx[:, None]

        g = G[idx]  # (m, k)

        # Gestion des distances nulles: si un voxel tombe sur un point
        zero = (d[:, 0] == 0.0)
        if np.any(zero):
            out[start:end][zero] = g[zero, 0].astype(np.float32)

        # Pour les autres, IDW
        nz = ~zero
        if np.any(nz):
            dnz = d[nz]
            gnz = g[nz]

            w = 1.0 / np.power(dnz, power)  # (m_nz, k)
            num = np.sum(w * gnz, axis=1)
            den = np.sum(w, axis=1)
            out[start:end][nz] = (num / den).astype(np.float32)

    return out

grades_flat = idw_kdtree(tree, centers, G, k=K, power=IDW_POWER, chunk_size=200_000)

# Remettre en volume (nz, ny, nx) comme votre V
# Note: meshgrid indexing="xy" donne (ny,nx,nz) => on transpose/reshape proprement
V = grades_flat.reshape((ny, nx, nz), order="C").transpose(2, 0, 1)  # -> (nz, ny, nx)



# --------------------------------------------------
# Calcul minier: tonnage, teneur moyenne, métal contenu
# --------------------------------------------------
DENSITY_T_PER_M3 = 2.7
CUTOFF = 1.5  # g/t

voxel_volume_m3 = DX * DY * DZ
voxel_tonnes = voxel_volume_m3 * DENSITY_T_PER_M3  # t par cellule

grade = V.astype(np.float64).ravel()  # 1 valeur par cellule

# Masque minerai (cutoff)
is_ore = grade >= CUTOFF

# (Optionnel) si vous avez un masque de domaine: is_domain (bool, même taille que V)
# is_ore = is_ore & is_domain.ravel()

ore_grades = grade[is_ore]

tonnage_total_t = ore_grades.size * voxel_tonnes

# Métal contenu (grammes) = sum(grade[g/t] * tonnes[t])
metal_grams = np.sum(ore_grades * voxel_tonnes)

# Teneur moyenne pondérée (g/t) = metal_grams / tonnes
avg_grade_gt = metal_grams / tonnage_total_t if tonnage_total_t > 0 else float("nan")

# Onces troy
TROY_OZ_PER_GRAM = 1.0 / 31.1034768
metal_oz = metal_grams * TROY_OZ_PER_GRAM

print("----- RÉSULTATS (cutoff {:.2f} g/t) -----".format(CUTOFF))
print(f"Voxels minerai (nb): {ore_grades.size}")
print(f"Tonnage (t): {tonnage_total_t:,.2f}")
print(f"Teneur moyenne (g/t): {avg_grade_gt:,.4f}")
print(f"Métal contenu (g): {metal_grams:,.2f}")
print(f"Métal contenu (oz troy): {metal_oz:,.2f}")





# Vous voulez des “cubes” (blocs) comme objets géométriques : exporter un VTU (UnstructuredGrid)

# Si votre objectif est d’avoir des blocs “séparés” (p. ex. seulement les voxels minerai, ou des tailles variables), un VTU est souvent plus approprié qu’un VTI.

# Option B1 : exporter uniquement les voxels minerai (beaucoup plus léger)

# Principe :

# vous créez la grille image,

# vous appliquez un seuil (cutoff) dans Python,

# vous convertissez en géométrie et sauvegardez en *.vtu (ou *.vtp).


# import pyvista as pv
# import numpy as np

# CUTOFF = 1.0

# nx = V.shape[2]; ny = V.shape[1]; nz = V.shape[0]
# grid = pv.ImageData(dimensions=(nx+1, ny+1, nz+1),
#                     spacing=(DX, DY, DZ),
#                     origin=(xmin, ymin, zmin))
# grid.cell_data["GRADE"] = V.ravel(order="C")

# # Extraire cellules au-dessus du cutoff
# ore = grid.threshold(value=CUTOFF, scalars="GRADE")  # produit un UnstructuredGrid

# ore.save(rf"{chemin_vti}\ore_cutoff_1gpt.vtu")
# print("OK: VTU minerai écrit")

# Cas C — Vous voulez un VTK “des points” (vos échantillons) : VTP

# Si vous souhaitez visualiser vos points d’entrée (forages/composites) :

# import pyvista as pv
# import numpy as np

# cloud = pv.PolyData(P)          # P: (N,3)
# cloud.point_data["grade"] = G   # G: (N,)
# cloud.save(rf"{chemin_vti}\samples.vtp")
# print("OK: VTP points écrit")


# Quel choix pour vous ?

# Dans votre contexte (1.28 M voxels, tonnage/cutoff) :

# VTI = meilleur pour le block model régulier (complet, rapide à afficher).

# VTU = meilleur pour “seulement minerai” (cutoff) ou tailles variables / sélection.

# VTP = points d’échantillonnage.

# Je recommande : écrire 2 fichiers :

# block_model.vti (toute la grille, CellData GRADE)

# ore_cutoff_1gpt.vtu (seulement minerai) pour inspection rapide et calculs de volumes sur sous-ensemble

# Point de vigilance : ordre de flatt