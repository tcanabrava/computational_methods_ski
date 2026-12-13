import numpy as np
import make_plots as mp

def landing_points(n, h, rL, beta, betaP, betaL):
    """P, K, L as (x, z). Origin at the take-off edge, z negative = below."""
    b, bP, bL = np.radians([beta, betaP, betaL])   # degrees -> radians
    K = (n, -h)                                    # K: straight from the definition
    P = (n - rL * (np.sin(bP) - np.sin(b)),        # back along the circle
         -h + rL * (np.cos(b) - np.cos(bP)))       # ...and a bit higher up
    L = (n + rL * (np.sin(b) - np.sin(bL)),        # forward from K
         -h - rL * (np.cos(bL) - np.cos(b)))       # down from K
    return P, K, L


def knoll(x, P, w, betaP):
    Px, Pz = P
    beta0 = betaP / 6
    t0, tP = np.tan(np.radians([beta0, betaP]))
    u = -Pz - w / 40 - Px * t0
    v = Px * (tP - t0)
    r = x / Px
    return -w / 40 - x * t0 - (3 * u - v) * r**2 + (2 * u - v) * r**3


def make_hill(n, h, rL, beta, betaP, betaL, w, r2=100.0):
    """Return hill(X): ground height at any X (origin at the take-off edge)."""
    P, K, L = landing_points(n, h, rL, beta, betaP, betaL)
    b, bL = np.radians([beta, betaL])
    Cx, Cz = n + rL * np.sin(b), -h + rL * np.cos(b)   # centre of the landing circle
    tL = np.tan(bL)
    D = r2 * tL                                        # length of the transition
    zU = L[1] - tL * D / 2                             # height where it becomes flat

    def hill(X):
        X = np.asarray(X, dtype=float)
        knoll_z = knoll(X, P, w, betaP)
        arc_z = Cz - np.sqrt(np.maximum(rL**2 - (X - Cx)**2, 0.0))
        dx = X - L[0]
        trans_z = L[1] - tL * dx + tL / (2 * D) * dx**2
        return np.select([X <= P[0], X <= L[0], X <= L[0] + D],
                         [knoll_z, arc_z, trans_z], default=zU)
    return hill

def along_slope(hill, X, N=4000):
    """Distance from the take-off to X, measured along the hill surface."""
    xs = np.linspace(0, X, N)
    zs = hill(xs)
    return float(np.sum(np.hypot(np.diff(xs), np.diff(zs))))

def fis_params(K, HS, beta, v0_kmh):
    """Public hill numbers -> the six numbers make_hill needs (FIS formulas)."""
    w = K                                    # K-point distance = w
    v0 = v0_kmh / 3.6                        # km/h -> m/s
    vK = 0.68 * v0 + 12.44                   # landing speed at K
    rL = (HS - w) * vK / 1.4                 # radius of the landing circle
    betaL = beta - (1.4 / vK) * (180 / np.pi)
    betaP = beta + 3.0                       # for an 11 deg table
    hn = ((w / 800 + 0.400) + (w / 1000 + 0.480)) / 2   # middle of allowed h/n
    gamma = np.arctan(hn)                    # angle of the straight line T -> K
    n = w * np.cos(gamma) / 1.005
    h = w * np.sin(gamma) / 1.005
    return dict(n=n, h=h, rL=rL, beta=beta, betaP=betaP, betaL=betaL, w=w)


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # FIS worked example: the answers are known
    P, K, L = landing_points(n=78.47, h=43.16, rL=200,
                             beta=33.0, betaP=35.5, betaL=30.23)
    for name, pt in zip("PKL", (P, K, L)):
        print(name, round(pt[0], 2), round(pt[1], 2))

    w = 90
    print("start:", knoll(0, P, w, 35.5))          # should be -2.25
    print("at P :", knoll(P[0], P, w, 35.5))       # should be -38.25
    d = 1e-4
    slope = (knoll(P[0], P, w, 35.5) - knoll(P[0] - d, P, w, 35.5)) / d
    print("slope at P:", slope, "should be", -np.tan(np.radians(35.5)))

    # the whole hill
    hill = make_hill(78.47, 43.16, 200, 33.0, 35.5, 30.23, w=90)
    xs = np.linspace(0, 160, 800)
    plt.plot(xs, hill(xs), label="FIS example hill")
    for name, (x, z) in zip("PKL", (P, K, L)):
        plt.plot(x, z, "o")
        plt.annotate(name, (x, z), xytext=(5, 5), textcoords="offset points")
    plt.axis("equal"); plt.grid(alpha=0.3); plt.legend()
    plt.savefig("figures/hill_example.png", dpi=150)
    print("saved figures/hill_example.png")

    import make_plots as mp

    HILLS = {                                   # public data: K, HS, slope at K, inrun speed
        "Okurayama (Sapporo)": dict(K=123, HS=137, beta=34.0, v0_kmh=95),
        "Olympiaschanze (Garmisch)": dict(K=125, HS=142, beta=34.7, v0_kmh=94.3),
        "Letalnica (Planica)": dict(K=200, HS=240, beta=33.2, v0_kmh=108),
    }

    plt.figure(figsize=(10, 5))
    xs = np.linspace(0, 300, 1500)
    for name, public in HILLS.items():
        hill = make_hill(**fis_params(**public))
        ts, path = mp.simulate(mp.make_f(), mp.start_state(0.0), 0.01, hill)
        X = path[-1, 0]
        print(f"{name:28s} landing {X:6.1f} m horizontal, "
              f"{along_slope(hill, X):6.1f} m along slope   (K {public['K']}, HS {public['HS']})")
        line, = plt.plot(xs, hill(xs), label=name)
        plt.plot(X, path[-1, 1], "o", color=line.get_color(), ms=8)
    plt.axis("equal"); plt.grid(alpha=0.3); plt.legend()
    plt.savefig("figures/hills_compared.png", dpi=150)
    print("saved figures/hills_compared.png")

        # --- Extra 1: height above the ground during the flight ---
    plt.figure(figsize=(9, 4))
    for name, public in HILLS.items():
        hill = make_hill(**fis_params(**public))
        ts, path = mp.simulate(mp.make_f(), mp.start_state(0.0), 0.01, hill)
        X, Y = path[:, 0], path[:, 1]
        clearance = Y - hill(X)                       # gap between jumper and ground
        i = np.argmax(clearance)                      # where the gap is biggest
        print(f"{name:28s} highest above ground: {clearance[i]:.1f} m at X = {X[i]:.1f}")
        plt.plot(X, clearance, label=name)
    plt.axhline(6, ls="--", color="gray", label="~6 m (FIS design idea)")
    plt.xlabel("X (m)"); plt.ylabel("height above ground (m)")
    plt.grid(alpha=0.3); plt.legend()
    plt.savefig("figures/height_above_ground.png", dpi=150)
    print("saved figures/height_above_ground.png")