import numpy as np
import pandas as pd
import math
from utils import lecture_pscop, creer_points
from variables import sql_vti, BBOX, chemin_vti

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

# --------------------------------------------------
# Interpolation IDW 3D
# Calcul distances aux points P
# Prend les MAX_NEIGHBORS = 12 plus proches.
# Calcule les poids w(i) = 1/d(i)^2
# Renvoie la moyenne pondérée

# --------------------------------------------------
IDW_POWER = 2.0
MAX_NEIGHBORS = 12

def idw(x, y, z):
    d = np.sqrt((P[:,0]-x)**2 + (P[:,1]-y)**2 + (P[:,2]-z)**2)
    idx = np.argsort(d)[:MAX_NEIGHBORS]
    d = d[idx]
    g = G[idx]

    # éviter division par zéro
    if d[0] == 0:
        return g[0]

    w = 1.0 / (d ** IDW_POWER)
    return np.sum(w * g) / np.sum(w)

# Volume scalaire
V = np.zeros((nz, ny, nx), dtype=np.float32)

for k, z in enumerate(zs):
    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            V[k, j, i] = idw(x, y, z)

# --------------------------------------------------
# Écriture VTI (VTK ImageData) avec un champ CellData GRADE.
# V a la forme (nz, ny, nx) : une valeur par cellule.
# --------------------------------------------------
def write_vti(filename, data, origin, spacing):
    nz, ny, nx = data.shape
    ox, oy, oz = origin
    dx, dy, dz = spacing

    with open(filename, "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0"?>\n')
        f.write('<VTKFile type="ImageData" version="0.1" byte_order="LittleEndian">\n')
        f.write(f'  <ImageData Origin="{ox} {oy} {oz}" '
                f'Spacing="{dx} {dy} {dz}" '
                f'WholeExtent="0 {nx} 0 {ny} 0 {nz}">\n')
        f.write(f'    <Piece Extent="0 {nx} 0 {ny} 0 {nz}">\n')
        f.write('      <CellData Scalars="GRADE">\n')
        f.write('        <DataArray type="Float32" Name="GRADE" format="ascii">\n')

        for v in data.flatten(order="C"):
            f.write(f"{v} ")

        f.write('\n        </DataArray>\n')
        f.write('      </CellData>\n')
        f.write('    </Piece>\n')
        f.write('  </ImageData>\n')
        f.write('</VTKFile>\n')

# write_vti(
#     rf'{chemin_vti}\block_model.vti',
#     V,
#     origin=(xmin, ymin, zmin),
#     spacing=(DX, DY, DZ)
# )

print("OK : block_model.vti généré")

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






# 3. ParaView : Threshold + volume + tonnage

# 3.1 Charger le bloc
# Open → block_model.vti
# Apply

# 3.2 Seuil (cutoff)
# Filters → Threshold
# Scalars = GRADE
# Exemple :
# GRADE >= 0.5
# Apply

# 3.3 Calcul du volume
# Filters → Integrate Variables
# Apply
# 	Dans l’onglet Information :

# volume = volume total (m³ si coordonnées en mètres)

# 3.4 Calcul du tonnage
# Option simple (densité constante)

# Calculator
# Expression :
# GRADE * 0 + ρ


# (ou créez un champ DENSITY)
# Puis :
# tonnage = Volume * ρ

# Exemple :
# ρ = 2.7 t/m³
# tonnage = volume × 2.7


# 4. Points critiques (très important)
# ⚠️ Ce bloc modèle est :
# interpolé (IDW simple)
# non contraint géologiquement
# sans anisotropie
# sans domaines

# 👉 Suffisant pour :
# perception volumique,
# ordre de grandeur,
# exploration / démonstration,
# comparaison de scénarios.

# 👉 Pas suffisant pour :
# estimation de ressources officielle (NI 43-101),
# réserves.
# Mais c’est exactement le bon niveau pour remplacer Leapfrog dans un contexte exploratoire / R&D.