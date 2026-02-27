import numpy as np

# --------------------------------------------------
# KRIGING (Ordinary Kriging) - version simple et robuste
# --------------------------------------------------

def variogram_spherical(h, nugget=0.0, sill=1.0, rang=50.0):
    """
    Variogramme sphérique γ(h).

    Paramètres:
      nugget (c0) : effet pépite (bruit / micro-variabilité)
      sill (C)    : palier (variance totale)
      rang (a)    : portée (au-delà, plus de corrélation)

    γ(h) ~ 0 (ou nugget) quand h≈0 ; γ(h) -> sill quand h>=rang
    """
    h = np.asarray(h, dtype=float)
    gamma = np.empty_like(h, dtype=float)

    hr = h / float(rang)
    inside = hr < 1.0

    gamma[~inside] = sill
    gamma[inside] = nugget + (sill - nugget) * (1.5 * hr[inside] - 0.5 * (hr[inside] ** 3))
    return gamma


def ordinary_kriging_point(x, y, z, P, G,
                           max_neighbors=12,
                           nugget=0.05, sill=1.0, rang=50.0,
                           diag_jitter=1e-10):
    """
    Ordinary Kriging (OK) pour estimer au point p0=(x,y,z).

    Construit:
        [ Γ   1 ] [ w ] = [ γ0 ]
        [ 1^T 0 ] [ μ ]   [  1 ]

    où:
      Γ_ij = γ(||Pi-Pj||)
      γ0_i = γ(||Pi-p0||)
      somme(w)=1 imposée par μ (Lagrange)

    Retour:
      estimate, kriging_variance, w, mu
    """

    # --- 1) choisir les k voisins (même logique que ton IDW)
    d0 = np.sqrt((P[:, 0] - x) ** 2 + (P[:, 1] - y) ** 2 + (P[:, 2] - z) ** 2)
    idx = np.argsort(d0)[:max_neighbors]
    Pn = P[idx]
    Gn = G[idx]
    d0n = d0[idx]

    # Cas exact sur un échantillon
    if d0n[0] == 0.0:
        return float(Gn[0]), 0.0, np.array([1.0] + [0.0]*(len(idx)-1)), 0.0

    # --- 2) distances hij entre voisins (k x k)
    diff = Pn[:, None, :] - Pn[None, :, :]
    hij = np.sqrt(np.sum(diff ** 2, axis=2))

    # --- 3) construire Γ et γ0 via variogramme
    Gamma = variogram_spherical(hij, nugget=nugget, sill=sill, rang=rang)
    gamma0 = variogram_spherical(d0n, nugget=nugget, sill=sill, rang=rang)

    k = len(idx)

    # IMPORTANT: aider la stabilité numérique
    # - on évite que la matrice soit trop mal conditionnée
    # - diag_jitter minuscule, sans effet géostat notable
    Gamma = Gamma.copy()
    np.fill_diagonal(Gamma, np.diag(Gamma) + diag_jitter)

    # --- 4) système OK (k+1 x k+1)
    A = np.zeros((k + 1, k + 1), dtype=float)
    A[:k, :k] = Gamma
    A[:k, k] = 1.0
    A[k, :k] = 1.0
    A[k, k] = 0.0

    b = np.zeros(k + 1, dtype=float)
    b[:k] = gamma0
    b[k] = 1.0

    # --- 5) résoudre pour [w, μ]
    try:
        sol = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        sol = np.linalg.lstsq(A, b, rcond=None)[0]

    w = sol[:k]
    mu = sol[k]

    # --- 6) estimation et variance
    estimate = float(np.dot(w, Gn))
    krig_var = float(np.dot(w, gamma0) + mu)

    return estimate, krig_var, w, mu


def fill_voxels_with_kriging(P, G, xs, ys, zs,
                            max_neighbors=12,
                            nugget=0.05, sill=1.0, rang=50.0,
                            return_variance=False):
    """
    Remplit un volume voxelisé avec Ordinary Kriging.
    Identique à ton IDW, mais l'estimateur est kriging.

    Retour:
      V_k  (nz,ny,nx)
      KVar (nz,ny,nx) optionnel
    """
    nz, ny, nx = len(zs), len(ys), len(xs)
    V_k = np.zeros((nz, ny, nx), dtype=np.float32)
    KVar = np.zeros((nz, ny, nx), dtype=np.float32) if return_variance else None

    for kz, z in enumerate(zs):
        for jy, y in enumerate(ys):
            for ix, x in enumerate(xs):
                est, kvar, _, _ = ordinary_kriging_point(
                    x, y, z, P, G,
                    max_neighbors=max_neighbors,
                    nugget=nugget, sill=sill, rang=rang
                )
                V_k[kz, jy, ix] = est
                if return_variance:
                    KVar[kz, jy, ix] = kvar

    return (V_k, KVar) if return_variance else (V_k, None)


# -------------------
# Exemple d'utilisation (plug-in dans ton script)
# -------------------
# Starter “raisonnable”:
# - sill ≈ variance des grades
# - nugget ≈ 5% du sill (à ajuster)
# - rang ≈ ordre de grandeur du spacing forage (à ajuster)
#
# sill0 = float(np.var(G)) if np.var(G) > 0 else 1.0
# nugget0 = 0.05 * sill0
# rang0 = 50.0
#
# V_krig, KVar = fill_voxels_with_kriging(
#     P, G, xs, ys, zs,
#     max_neighbors=12,
#     nugget=nugget0, sill=sill0, rang=rang0,
#     return_variance=True
# )
# V = V_krig
