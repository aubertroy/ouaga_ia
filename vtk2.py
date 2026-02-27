import math
import numpy as np
import pandas as pd


# ============================================================
# PARAMÈTRES D’ADAPTATION (à régler une fois)
# ============================================================

# Fichiers d'entrée
chemin = r"d:\python\ouaga\outputs\vtk"
COLLAR_CSV = rf'{chemin}\collets.csv'        # export collets2
ASSAYS_CSV = rf'{chemin}\analyses.csv'       # export echn2/analyses2 joint: doit contenir FROM/TO et GRADE
SURVEY_CSV = rf'{chemin}\arpentage.csv'              # ex: "arpentage.csv" si vous l'avez; sinon None

# Noms de colonnes - collar
COL_HOLEID = "forageid"
COL_X = "utm_east"
COL_Y = "utm_north"
COL_Z = "utm_rl"

# Noms de colonnes - assays/composites
A_HOLEID = "forageid"
A_FROM = "m_de"
A_TO = "m_a"
A_GRADE = "avg"          # ou autre champ

# Survey (si fichier séparé)
S_HOLEID = "forageid"
S_AT = "profondeur"            # profondeur station
S_AZ = "direction"             # azimut
S_DIP = "pendage"              # dip

# Convention azimut/dip
AZ_0_IS_NORTH = True           # True: 0=N, 90=E (le plus courant en forage)
DIP_POSITIVE_DOWN = False       # True: dip positif vers le bas; False: dip négatif vers le bas

# Classes "popsicle" (stérile/faible/moyen/haut) basées sur GRADE
# Exemple: stérile <=0, faible 0-0.5, moyen 0.5-1.5, haut >1.5
CUT_STERILE = 0.0
CUT_LOW = 0.5
CUT_HIGH = 1.5

# Rayon pour effet Leapfrog (en unités de vos coordonnées)
# Option A: constant
RADIUS_CONSTANT = 0.8

# Option B: rayon variable selon la teneur (décommentez plus bas si voulu)
USE_RADIUS_BY_GRADE = False
RADIUS_MIN = 0.4
RADIUS_MAX = 1.2

# Petits "gaps" entre segments pour accent Leapfrog (0 = aucun)
# ex: 0.02 = coupe 2 cm au début et à la fin de chaque intervalle (si vos unités sont en mètres)
GAP_TRIM = 0.0


# ============================================================
# GÉOMÉTRIE / TRAJECTOIRE
# ============================================================

def unit_vector_from_az_dip(az_deg: float, dip_deg: float) -> np.ndarray:
    """
    Retourne un vecteur unitaire (dx, dy, dz) pour intégrer la trajectoire.
    Convention:
      - Azimut: si AZ_0_IS_NORTH=True alors 0=N, 90=E (horaire)
      - Dip: géré via DIP_POSITIVE_DOWN
      - z positif vers le haut -> un dip "vers le bas" implique dz négatif
    """
    az = float(az_deg)
    dip = float(dip_deg)

    # Normaliser dip selon convention
    # Si dip est négatif vers le bas dans vos données, mettez DIP_POSITIVE_DOWN=False
    if not DIP_POSITIVE_DOWN:
        dip = -dip  # convertir en "positif vers le bas"

    az_rad = math.radians(az)
    dip_rad = math.radians(dip)

    # Horizontal
    h = math.cos(dip_rad)

    if AZ_0_IS_NORTH:
        dx = h * math.sin(az_rad)  # Est
        dy = h * math.cos(az_rad)  # Nord
    else:
        # 0 = Est, 90 = Nord (moins courant)
        dx = h * math.cos(az_rad)
        dy = h * math.sin(az_rad)

    dz = -math.sin(dip_rad)       # vers le bas => z diminue

    v = np.array([dx, dy, dz], dtype=float)
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


def build_breaks(station_depths: np.ndarray, total_length: float) -> np.ndarray:
    d = np.unique(np.asarray(station_depths, dtype=float))
    d = d[np.isfinite(d)]
    if d.size == 0:
        return np.array([0.0, total_length], dtype=float)
    if d[0] != 0.0:
        d = np.insert(d, 0, 0.0)
    if d[-1] != total_length:
        d = np.append(d, total_length)
    d = np.clip(d, 0.0, total_length)
    d = np.unique(d)
    if d.size < 2:
        d = np.array([0.0, total_length], dtype=float)
    return d


def point_at_depth(collar_xyz: np.ndarray, breaks: np.ndarray, dirs: np.ndarray, depth: float) -> np.ndarray:
    depth = float(depth)
    depth = max(0.0, min(depth, float(breaks[-1])))

    p = collar_xyz.astype(float).copy()
    for i in range(len(breaks) - 1):
        d0, d1 = float(breaks[i]), float(breaks[i + 1])
        if depth <= d0:
            break
        seg = min(depth, d1) - d0
        if seg > 0:
            p += dirs[i] * seg
        if depth < d1:
            break
    return p


# ============================================================
# VTP (PolyData) - lignes + CellData
# ============================================================

def write_vtp_lines(filename: str,
                    points: np.ndarray,
                    connectivity: np.ndarray,
                    offsets: np.ndarray,
                    cell_data: dict):
    points = np.asarray(points, dtype=float)
    connectivity = np.asarray(connectivity, dtype=int)
    offsets = np.asarray(offsets, dtype=int)

    n_points = points.shape[0]
    n_lines = offsets.shape[0]

    def join(arr):
        return " ".join(str(x) for x in arr)

    with open(filename, "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0"?>\n')
        f.write('<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian">\n')
        f.write('  <PolyData>\n')
        f.write(f'    <Piece NumberOfPoints="{n_points}" NumberOfLines="{n_lines}">\n')

        f.write('      <Points>\n')
        f.write('        <DataArray type="Float32" NumberOfComponents="3" format="ascii">\n')
        for p in points:
            f.write(f"          {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")
        f.write('        </DataArray>\n')
        f.write('      </Points>\n')

        f.write('      <Lines>\n')
        f.write('        <DataArray type="Int32" Name="connectivity" format="ascii">\n')
        f.write("          " + join(connectivity.tolist()) + "\n")
        f.write('        </DataArray>\n')
        f.write('        <DataArray type="Int32" Name="offsets" format="ascii">\n')
        f.write("          " + join(offsets.tolist()) + "\n")
        f.write('        </DataArray>\n')
        f.write('      </Lines>\n')

        f.write('      <CellData>\n')
        for name, arr in cell_data.items():
            arr = np.asarray(arr)
            if arr.shape[0] != n_lines:
                raise ValueError(f"CellData '{name}': {arr.shape[0]} valeurs, attendu {n_lines}.")
            vtk_type = "Float32" if np.issubdtype(arr.dtype, np.floating) else "Int32"
            f.write(f'        <DataArray type="{vtk_type}" Name="{name}" format="ascii">\n')
            f.write("          " + join(arr.tolist()) + "\n")
            f.write('        </DataArray>\n')
        f.write('      </CellData>\n')

        f.write('    </Piece>\n')
        f.write('  </PolyData>\n')
        f.write('</VTKFile>\n')


# ============================================================
# PIPELINE PRINCIPAL
# ============================================================

def classify_grade(g):
    # 0=stérile, 1=faible, 2=moyen, 3=haut
    if not np.isfinite(g):
        return 0
    if g <= CUT_STERILE:
        return 0
    if g < CUT_LOW:
        return 1
    if g < CUT_HIGH:
        return 2
    return 3


def main():
    # -----------------------------
    # Lire collar
    # -----------------------------
    collar = pd.read_csv(COLLAR_CSV)
    needed = {COL_HOLEID, COL_X, COL_Y, COL_Z}
    missing = needed - set(collar.columns)
    if missing:
        raise ValueError(f"Collar: colonnes manquantes: {missing}")

    collar = collar[[COL_HOLEID, COL_X, COL_Y, COL_Z]].copy()
    collar[COL_HOLEID] = collar[COL_HOLEID].astype(str)

    collar_dict = {}
    for r in collar.itertuples(index=False):
        collar_dict[getattr(r, COL_HOLEID)] = np.array([getattr(r, COL_X), getattr(r, COL_Y), getattr(r, COL_Z)], dtype=float)

    # -----------------------------
    # Lire assays / composites
    # -----------------------------
    assays = pd.read_csv(ASSAYS_CSV)
    needed = {A_HOLEID, A_FROM, A_TO, A_GRADE}
    missing = needed - set(assays.columns)
    if missing:
        raise ValueError(f"Assays: colonnes manquantes: {missing}")

    assays = assays[[A_HOLEID, A_FROM, A_TO, A_GRADE]].copy()
    assays[A_HOLEID] = assays[A_HOLEID].astype(str)
    assays[A_FROM] = pd.to_numeric(assays[A_FROM], errors="coerce")
    assays[A_TO] = pd.to_numeric(assays[A_TO], errors="coerce")
    assays[A_GRADE] = pd.to_numeric(assays[A_GRADE], errors="coerce")

    # Nettoyage minimal
    assays = assays.dropna(subset=[A_FROM, A_TO])
    assays = assays[assays[A_TO] > assays[A_FROM]]

    # Option gap (trim) pour séparer visuellement les segments
    if GAP_TRIM > 0:
        assays[A_FROM] = assays[A_FROM] + GAP_TRIM
        assays[A_TO] = assays[A_TO] - GAP_TRIM
        assays = assays[assays[A_TO] > assays[A_FROM]]

    # -----------------------------
    # Lire survey (ou le générer)
    # -----------------------------
    if SURVEY_CSV is not None:
        survey = pd.read_csv(SURVEY_CSV)
        needed = {S_HOLEID, S_AT, S_AZ, S_DIP}
        missing = needed - set(survey.columns)
        if missing:
            raise ValueError(f"Survey: colonnes manquantes: {missing}")

        survey = survey[[S_HOLEID, S_AT, S_AZ, S_DIP]].copy()
        survey[S_HOLEID] = survey[S_HOLEID].astype(str)
        survey[S_AT] = pd.to_numeric(survey[S_AT], errors="coerce")
        survey[S_AZ] = pd.to_numeric(survey[S_AZ], errors="coerce")
        survey[S_DIP] = pd.to_numeric(survey[S_DIP], errors="coerce")
        survey = survey.dropna(subset=[S_AT, S_AZ, S_DIP])

    else:
        # Cas "compensation": vous n’avez pas de survey séparé.
        # On prend direction/pendage “dominants” depuis les assays si dispo dans votre export,
        # sinon on fixe une valeur par défaut.
        # (Adaptez ici si vos champs direction/pendage sont dans votre table assays.)
        default_az = 45.0
        default_dip = 60.0

        # On fabrique 2 stations par trou : 0 et longueur max observée
        # en réutilisant le même az/dip par trou (suffisant pour visualisation)
        rows = []
        for bhid, g in assays.groupby(A_HOLEID, sort=False):
            if bhid not in collar_dict:
                continue
            max_to = float(np.nanmax(g[A_TO].values))
            # 2 stations
            rows.append((bhid, 0.0, default_az, default_dip))
            rows.append((bhid, max_to, default_az, default_dip))

        survey = pd.DataFrame(rows, columns=[S_HOLEID, S_AT, S_AZ, S_DIP])

    # Index survey par trou
    survey_by_hole = {}
    for bhid, g in survey.groupby(S_HOLEID, sort=False):
        g = g.dropna(subset=[S_AT, S_AZ, S_DIP]).sort_values(S_AT)
        if len(g) == 0:
            continue
        survey_by_hole[str(bhid)] = g

    # -----------------------------
    # Construire segments + CellData
    # -----------------------------
    points = []
    connectivity = []
    offsets = []

    grade_cell = []
    class_cell = []
    radius_cell = []
    hole_cell = []   # optionnel: garder holeid sous forme numérique (hash)
    from_cell = []
    to_cell = []

    idx_pt = 0

    # normalisation rayon variable (si activée)
    if USE_RADIUS_BY_GRADE:
        gmin = float(np.nanmin(assays[A_GRADE].values)) if np.isfinite(np.nanmin(assays[A_GRADE].values)) else 0.0
        gmax = float(np.nanmax(assays[A_GRADE].values)) if np.isfinite(np.nanmax(assays[A_GRADE].values)) else 1.0
        denom = (gmax - gmin) if (gmax - gmin) != 0 else 1.0

    for r in assays.itertuples(index=False):
        bhid = getattr(r, A_HOLEID)
        d_from = float(getattr(r, A_FROM))
        d_to = float(getattr(r, A_TO))
        grade = float(getattr(r, A_GRADE)) if np.isfinite(getattr(r, A_GRADE)) else float("nan")

        if bhid not in collar_dict:
            continue
        if bhid not in survey_by_hole:
            continue

        collar_xyz = collar_dict[bhid]
        s = survey_by_hole[bhid]

        depths = s[S_AT].values.astype(float)
        azs = s[S_AZ].values.astype(float)
        dips = s[S_DIP].values.astype(float)

        total_length = float(max(np.nanmax(depths), d_to))

        breaks = build_breaks(depths, total_length)

        # direction par segment: station la plus récente au début du segment
        dirs = []
        for i in range(len(breaks) - 1):
            d0 = breaks[i]
            j = np.searchsorted(depths, d0, side="right") - 1
            j = int(np.clip(j, 0, len(depths) - 1))
            dirs.append(unit_vector_from_az_dip(azs[j], dips[j]))
        dirs = np.vstack(dirs)

        p0 = point_at_depth(collar_xyz, breaks, dirs, d_from)
        p1 = point_at_depth(collar_xyz, breaks, dirs, d_to)

        points.append(p0)
        points.append(p1)

        connectivity.extend([idx_pt, idx_pt + 1])
        idx_pt += 2
        offsets.append(len(connectivity))

        cls = classify_grade(grade)

        if USE_RADIUS_BY_GRADE and np.isfinite(grade):
            t = (grade - gmin) / denom
            t = float(np.clip(t, 0.0, 1.0))
            radius = RADIUS_MIN + t * (RADIUS_MAX - RADIUS_MIN)
        else:
            radius = float(RADIUS_CONSTANT)

        grade_cell.append(grade if np.isfinite(grade) else 0.0)
        class_cell.append(int(cls))
        radius_cell.append(float(radius))

        # Attributs utiles pour debug/filtrer
        hole_cell.append(abs(hash(bhid)) % (2**31 - 1))
        from_cell.append(d_from)
        to_cell.append(d_to)

    if not points:
        raise RuntimeError("Aucun segment généré. Vérifiez vos IDs et vos colonnes.")

    points = np.vstack(points)
    connectivity = np.array(connectivity, dtype=int)
    offsets = np.array(offsets, dtype=int)

    cell_data = {
        "GRADE": np.array(grade_cell, dtype=np.float32),
        "CLASS": np.array(class_cell, dtype=np.int32),
        "RADIUS": np.array(radius_cell, dtype=np.float32),
        "FROM": np.array(from_cell, dtype=np.float32),
        "TO": np.array(to_cell, dtype=np.float32),
        "HOLE_HASH": np.array(hole_cell, dtype=np.int32),
    }

    out = rf'{chemin}\cmp_leapfrog_like.vtp'
    write_vtp_lines(out, points, connectivity, offsets, cell_data)
    print("OK:", out)
    print("Dans ParaView: Open -> Apply -> (Cell Data to Point Data) -> Tube -> Color by CLASS ou GRADE")


if __name__ == "__main__":
    main()


# Procédure ParaView (rendu “Leapfrog”)
# Ouvrir cmp_leapfrog_like.vtp → Apply
# Filtre Cell Data to Point Data → Apply
# Filtre Tube → Apply
# cocher Vary Radius By Scalar = RADIUS
# augmenter Number of Sides (12–24)
# Coloration :
# CLASS (discret) ou GRADE (continu)

# Comment l’adapter à vos exports réels (sans me renvoyer de questions)
# Les ajustements se font uniquement en haut du script :
# Si vos CSV s’appellent autrement : COLLAR_CSV, ASSAYS_CSV, SURVEY_CSV
# Si vos colonnes diffèrent : COL_*, A_*, S_*
# Si votre pendage est déjà négatif vers le bas (fréquent) : mettre DIP_POSITIVE_DOWN = False
# Si vos coordonnées sont en mètres UTM et que vous voulez des “tubes de carottes” réalistes : 
# ajuster RADIUS_CONSTANT (ex. 0.03 à 0.06 si vous voulez 3–6 cm, mais attention aux unités)

# Si vous voulez coller exactement à votre schéma (collets2 + arpentage + analyses2)
# Voici les mappings usuels que je vois dans vos extraits :
# collets2 : forageid, utm_east, utm_north, utm_rl
# arpentage : forageid, profondeur, direction, pendage
# analyses2/echn2 : forageid, m_de, m_a, teneur_or

# Le script est déjà aligné sur cela; dans la majorité des cas vous n’aurez qu’à pointer les bons CSV.
# Si vous collez ici les 10 premières lignes (en-tête inclus) de vos deux CSV (collar + assays) — 
# sans données sensibles si vous le souhaitez — je vous donnerai une version “zéro hypothèse” 
# (conventions confirmées, types, nettoyage, trous sans survey, etc.).



# Solution correcte (et standard) : calculer le volume explicitement
# Étape 1 — Ajouter le volume des cellules

# Sur la sortie de votre Threshold :

# Filters → Cell Size


# Ce filtre ajoute automatiquement :

# Volume (Cell Data)

# Area (si 2D)

# 👉 C’est LE filtre prévu pour ça.

# Étape 2 — Calculer le tonnage

# Maintenant seulement :

# Filters → Calculator


# Paramètres :

# Attribute Type : Cell Data

# Result Array Name : tonnage_cell

# Expression :

# Volume * 2.7


# ⚠️ Notez la majuscule : Volume, pas volume

# Étape 3 — Intégrer
# Filters → Integrate Variables


# 👉 La somme de tonnage_cell = tonnage total ore ≥ 1 g/t

# Pourquoi ça marche (et pourquoi avant non)
# Situation	volume dispo ?	Solution
# ImageData (VTI pur)	✅ parfois	volume
# Unstructured Grid	❌ non	Cell Size → Volume
# Après Threshold	❌ non	Cell Size

# Le Threshold transforme toujours la grille en Unstructured Grid, donc :

# Cell Size est obligatoire dès que vous filtrez.

# Ordre FINAL correct (votre cas)
# block_model.vti
#  → Threshold (GRADE ≥ 1)
#    → Cell Size
#      → Calculator (Volume * 2.7)
#        → Integrate Variables

# Les autres messages d’erreur (à ne PAS confondre)

# erreurs SHP / vtkExecutive → sans lien avec le tonnage

# non-tetrahedra cell → normal pour des voxels

# seul message critique ici : Undefined symbol: volume

# Conclusion (importante)

# ✅ Votre logique minière est correcte
# ✅ Le cutoff est correctement appliqué
# ❌ Il manquait Cell Size avant le Calculator
# ✅ Vous êtes maintenant à 1 filtre du résultat final

# 👉 Appliquez Cell Size, puis Volume * 2.7, et si vous voulez, envoyez la valeur finale d’Integrate Variables : je vous la valide (ordre de grandeur, cohérence géologique).