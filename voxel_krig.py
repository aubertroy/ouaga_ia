# --------------------------------------------------
# KRIGING (intro + implémentation simple)
# --------------------------------------------------

def explain_voxel_vs_interpolator():
    """
    OBJECTIF (pédagogique)
    ----------------------
    Mettre au clair une confusion fréquente:

    1) Le VOXEL (block model) = le SUPPORT / la GRILLE
       - C'est une discrétisation 3D de l'espace en cellules régulières.
       - Un voxel ne "calcule" rien. Il ne fait que porter une valeur (grade, densité, domaine, etc.)
       - Dans ton code: DX,DY,DZ + (xs,ys,zs) + le tableau V[nz,ny,nx] = ton block model voxelisé.

    2) L'INTERPOLATION / ESTIMATION = la MÉTHODE qui remplit les voxels
       - IDW, kriging, nearest neighbor, RBF, etc.
       - Dans ton code: idw(x,y,z) sert à estimer un grade au centre de chaque voxel.

    3) La vraie différence IDW vs KRIGING
       - IDW: pondère seulement par la distance (plus près = plus lourd). Aucun modèle de continuité.
       - Kriging: pondère par la distance *ET* par une loi de corrélation spatiale (variogramme).
         -> On résout un système linéaire pour obtenir des poids "optimaux" (au sens variance minimale).
         -> Bonus: le kriging fournit aussi une "variance de kriging" (incertitude locale).

    Résumé en une ligne:
    --------------------
    Voxel = la grille; Kriging/IDW = la manière de remplir la grille.
    """
    pass


def variogram_spherical(h, nugget=0.0, sill=1.0, rang=50.0):
    """
    Variogramme sphérique gamma(h).
    - nugget: effet pépite (discontinuité à l'origine)
    - sill: plateau total (nugget + contribution structurée)
    - rang: portée (range) : au-delà, gamma(h) ~ sill

    Formule:
      si h >= rang : gamma = sill
      sinon       : gamma = nugget + (sill-nugget) * [1.5*(h/r) - 0.5*(h/r)^3]
    """
    h = np.asarray(h, dtype=float)
    gamma = np.empty_like(h)

    hr = h / float(rang)
    inside = hr < 1.0

    gamma[~inside] = sill
    gamma[inside] = nugget + (sill - nugget) * (1.5 * hr[inside] - 0.5 * (hr[inside] ** 3))

    return gamma


def ordinary_kriging_point(x, y, z, P, G,
                           max_neighbors=12,
                           nugget=0.05, sill=1.0, rang=50.0):
    """
    Ordinary Kriging (OK) en 3D pour estimer un point (x,y,z).

    Étapes:
    1) Sélection des k plus proches voisins (comme ton IDW) pour limiter le coût.
    2) Construire le système krigeage:
         [ Γ   1 ] [ w ] = [ γ0 ]
         [ 1^T 0 ] [ μ ]   [  1 ]
       où:
         - Γ_ij = gamma(||pi - pj||) variogramme entre données i,j
         - γ0_i = gamma(||pi - p0||) variogramme entre donnée i et point à estimer
         - contrainte somme(w)=1 via le multiplicateur μ (Lagrange)

    3) Estimation: z*(p0) = somme_i w_i * G_i
    4) Variance de kriging (optionnelle): sigma_k^2 = somme_i w_i*γ0_i + μ
       (utile pour cartographier l'incertitude)

    Retour:
      (estimate, kriging_variance)
    """
    # Distances du point cible aux données
    d0 = np.sqrt((P[:, 0] - x) ** 2 + (P[:, 1] - y) ** 2 + (P[:, 2] - z) ** 2)
    idx = np.argsort(d0)[:max_neighbors]
    Pn = P[idx]
    Gn = G[idx]
    d0n = d0[idx]

    # Si on tombe pile sur un échantillon
    if d0n[0] == 0.0:
        return float(Gn[0]), 0.0

    # Matrice des distances entre voisins
    # (k x k)
    diff = Pn[:, None, :] - Pn[None, :, :]
    hij = np.sqrt(np.sum(diff ** 2, axis=2))

    # Γ = variogramme entre données
    Gamma = variogram_spherical(hij, nugget=nugget, sill=sill, rang=rang)

    # γ0 = variogramme entre données et point cible
    gamma0 = variogram_spherical(d0n, nugget=nugget, sill=sill, rang=rang)

    k = len(idx)

    # Construire le système OK (k+1 x k+1)
    A = np.zeros((k + 1, k + 1), dtype=float)
    A[:k, :k] = Gamma
    A[:k, k] = 1.0
    A[k, :k] = 1.0
    A[k, k] = 0.0

    b = np.zeros(k + 1, dtype=float)
    b[:k] = gamma0
    b[k] = 1.0

    # Résoudre pour [w, μ]
    # (avec un petit fallback pseudo-inverse si singularité)
    try:
        sol = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        sol = np.linalg.lstsq(A, b, rcond=None)[0]

    w = sol[:k]
    mu = sol[k]

    estimate = float(np.dot(w, Gn))
    krig_var = float(np.dot(w, gamma0) + mu)

    return estimate, krig_var


def fill_voxels_with_kriging(P, G, xs, ys, zs,
                            max_neighbors=12,
                            nugget=0.05, sill=1.0, rang=50.0,
                            return_variance=False):
    """
    Remplit un volume voxelisé (centres xs,ys,zs) avec Ordinary Kriging.
    --> exactement le même rôle que ta boucle IDW, mais avec kriging.

    Paramètres clés:
    - nugget/sill/rang: paramètres du variogramme (à ajuster)
    - max_neighbors: nombre de voisins utilisés

    Retour:
    - V_k (nz,ny,nx) : grades krigés par voxel
    - (optionnel) KVar (nz,ny,nx) : variance de kriging
    """
    nz, ny, nx = len(zs), len(ys), len(xs)
    V_k = np.zeros((nz, ny, nx), dtype=np.float32)

    KVar = np.zeros((nz, ny, nx), dtype=np.float32) if return_variance else None

    for k, z in enumerate(zs):
        for j, y in enumerate(ys):
            for i, x in enumerate(xs):
                est, kvar = ordinary_kriging_point(
                    x, y, z, P, G,
                    max_neighbors=max_neighbors,
                    nugget=nugget, sill=sill, rang=rang
                )
                V_k[k, j, i] = est
                if return_variance:
                    KVar[k, j, i] = kvar

    return (V_k, KVar) if return_variance else (V_k, None)


# -------------------
# Exemple d'utilisation (remplacer IDW par KRIGING)
# -------------------
# Paramètres variogramme "starter" (à ajuster selon tes données)
# - rang: ~ distance où la corrélation disparaît (souvent ordre de grandeur du spacing forage)
# - nugget: petite valeur >0 si bruit/variabilité courte
# - sill: variance totale (peut se calibrer via var(G) pour un départ)
#
# Départ raisonnable:
# sill0 = float(np.var(G)) if np.var(G) > 0 else 1.0
# V_krig, KVar = fill_voxels_with_kriging(P, G, xs, ys, zs,
#                                        max_neighbors=12,
#                                        nugget=0.05*sill0, sill=sill0, rang=50.0,
#                                        return_variance=True)
# V = V_krig  # <- ensuite ton threshold/tonnage fonctionne pareil




# Ce que ça “highlight” concrètement dans ton script
# Voxel : DX,DY,DZ, xs,ys,zs, V[nz,ny,nx] → c’est le support
# IDW : idw(x,y,z) → remplit les voxels par distance
# Kriging : ordinary_kriging_point(...) → remplit les voxels via variogramme + 
# système linéaire (poids optimaux + variance)


# Deux conseils (pragmatiques) pour que ce soit parlant
# Compare IDW vs kriging sur une coupe (slice z fixe) : 
# tu verras le lissage et l’effet du variogramme.
# Mets KVar en second champ VTI (si tu veux) pour visualiser l’incertitude : 
# plus élevé loin des forages.
# Si tu veux, je peux te donner une version qui écrit deux champs dans le VTI 
# (GRADE_OK et KVAR_OK) sans changer ParaView, ou une version anisotrope (direction/pendage) en restant “Python pur”.