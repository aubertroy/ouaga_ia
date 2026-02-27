import numpy as np

def variogram_spherical(h, nugget=0.0, sill=1.0, rang=50.0):
    """
    Variogramme sphérique γ(h).
    h : array-like (distances)
    nugget (c0), sill (C), rang (a/range)
    """
    h = np.asarray(h, dtype=float)
    gamma = np.empty_like(h, dtype=float)

    hr = h / float(rang)
    inside = hr < 1.0

    gamma[~inside] = sill
    gamma[inside] = nugget + (sill - nugget) * (1.5 * hr[inside] - 0.5 * (hr[inside] ** 3))
    return gamma


def build_ok_system(Pn, p0, nugget=0.0, sill=1.0, rang=50.0):
    """
    Construit le système Ordinary Kriging:
        [ Γ   1 ] [ w ] = [ γ0 ]
        [ 1^T 0 ] [ μ ]   [  1 ]
    où Γ_ij = γ(||Pi-Pj||) et γ0_i = γ(||Pi-p0||)

    Pn : (n,3) points voisins
    p0 : (3,) point à estimer
    Retour:
      A : (n+1,n+1)
      b : (n+1,)
    """
    Pn = np.asarray(Pn, dtype=float)
    p0 = np.asarray(p0, dtype=float)
    n = Pn.shape[0]

    # Distances hij entre points voisins
    diff = Pn[:, None, :] - Pn[None, :, :]
    hij = np.sqrt(np.sum(diff**2, axis=2))  # (n,n)

    # Distances di entre voisins et point cible
    d0 = np.sqrt(np.sum((Pn - p0)**2, axis=1))  # (n,)

    Gamma = variogram_spherical(hij, nugget=nugget, sill=sill, rang=rang)  # (n,n)
    gamma0 = variogram_spherical(d0, nugget=nugget, sill=sill, rang=rang)  # (n,)

    A = np.zeros((n + 1, n + 1), dtype=float)
    A[:n, :n] = Gamma
    A[:n, n] = 1.0
    A[n, :n] = 1.0
    A[n, n] = 0.0

    b = np.zeros(n + 1, dtype=float)
    b[:n] = gamma0
    b[n] = 1.0

    return A, b


def solve_ok_weights(Pn, p0, nugget=0.0, sill=1.0, rang=50.0):
    """
    Résout le système OK et renvoie:
      w : (n,) poids kriging
      mu: scalaire multiplicateur de Lagrange
      A, b : pour inspection (debug/validation)
    """
    A, b = build_ok_system(Pn, p0, nugget=nugget, sill=sill, rang=rang)

    # Solve (avec fallback si singularité)
    try:
        x = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        x = np.linalg.lstsq(A, b, rcond=None)[0]

    w = x[:-1]
    mu = x[-1]
    return w, mu, A, b


def ordinary_kriging_estimate(Pn, Gn, p0, nugget=0.0, sill=1.0, rang=50.0):
    """
    Estime la teneur au point p0 avec Ordinary Kriging + variance.
    """
    w, mu, A, b = solve_ok_weights(Pn, p0, nugget=nugget, sill=sill, rang=rang)

    zhat = float(np.dot(w, Gn))
    # variance de kriging (formule variogramme)
    # sigma_k^2 = sum_i w_i * gamma0_i + mu
    gamma0 = b[:-1]
    sigma2 = float(np.dot(w, gamma0) + mu)

    return zhat, sigma2, w, mu, A, b


# -------------------------
# Exemple (3 points, comme dans ton cas)
# -------------------------
Pn = np.array([
    [0.0, 0.0, 0.0],   # P1
    [2.0, 0.0, 0.0],   # P2
    [5.0, 0.0, 0.0],   # P3
])
Gn = np.array([2.0, 5.0, 4.0])      # teneurs g_i
p0 = np.array([1.0, 0.0, 0.0])      # point à estimer

# Paramètres variogramme (ex: nugget=0, sill=10, range=5)
zhat, sigma2, w, mu, A, b = ordinary_kriging_estimate(
    Pn, Gn, p0,
    nugget=0.0, sill=10.0, rang=5.0
)

print("A (matrice OK):\n", np.round(A, 6))
print("b (rhs):\n", np.round(b, 6))
print("w:", np.round(w, 10), "sum(w)=", w.sum())
print("mu:", mu)
print("Estimation z*:", zhat)
print("Variance sigma^2:", sigma2)
