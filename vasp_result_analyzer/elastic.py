"""Elastic constants from OUTCAR (IBRION 6 with ISIF >= 3).

VASP prints the stiffness tensor in kBar in the order XX YY ZZ XY YZ ZX;
the Voigt order used here (and by most references) is xx yy zz yz zx xy,
in GPa. "TOTAL ELASTIC MODULI" is the clamped-ion part plus the relaxation
of the ions; it is what to compare with experiment. A run that printed only
the ionic part (IBRION 7/8 with LEPSILON, no ISIF 3) has no total tensor
and gives None.

The moduli follow from C and S = C^-1 by the Voigt (upper) and Reuss
(lower) bounds and their Hill average; the tensor is mechanically stable
(Born) when all its eigenvalues are positive.
"""

#: Header of the block read; the others are partial tensors.
TOTAL_HEADER = "TOTAL ELASTIC MODULI (kBar)"
_PARTS = (
    ("SYMMETRIZED ELASTIC MODULI (kBar)", "clamped"),
    ("ELASTIC MODULI CONTR FROM IONIC RELAXATION (kBar)", "ionic"),
    (TOTAL_HEADER, "total"),
)
_VASP_ROWS = ("XX", "YY", "ZZ", "XY", "YZ", "ZX")
#: Voigt index -> VASP row/column: xx yy zz yz zx xy.
_TO_VOIGT = (0, 1, 2, 4, 5, 3)
KBAR_TO_GPA = 0.1


def _block(lines, start):
    """The 6x6 matrix (kBar, VASP order) of the block whose header is at *start*."""
    rows = {}
    for line in lines[start + 1 : start + 12]:
        parts = line.split()
        if parts and parts[0] in _VASP_ROWS and len(parts) == 7:
            try:
                rows[parts[0]] = [float(v) for v in parts[1:]]
            except ValueError:
                return None
    if len(rows) != 6:
        return None
    return [rows[name] for name in _VASP_ROWS]


def to_voigt(matrix_kbar):
    """The 6x6 VASP-order matrix in kBar as Voigt order in GPa."""
    return [
        [matrix_kbar[_TO_VOIGT[i]][_TO_VOIGT[j]] * KBAR_TO_GPA for j in range(6)]
        for i in range(6)
    ]


def read_outcar_text(text):
    """{"total", "clamped", "ionic"}: the last of each tensor in Voigt GPa (when printed)."""
    lines = text.splitlines()
    out = {}
    for n, line in enumerate(lines):
        stripped = line.strip()
        for header, key in _PARTS:
            if stripped == header:
                matrix = _block(lines, n)
                if matrix is not None:
                    out[key] = to_voigt(matrix)
    return out


def _moduli_lines(path):
    """The lines of OUTCAR from its first elastic-moduli block on, read line by
    line (an MD OUTCAR can be gigabytes); [] when there is none."""
    kept = []
    with open(path, encoding="latin-1") as f:
        for line in f:
            if kept or "ELASTIC MODULI" in line:
                kept.append(line)
    return kept


def has_tensor(path):
    """Whether the OUTCAR at *path* holds a total elastic tensor (read line by line)."""
    try:
        with open(path, encoding="latin-1") as f:
            return any(TOTAL_HEADER in line for line in f)
    except OSError:
        return False


def read_outcar(path):
    """read_outcar_text of the file; {} when it cannot be read."""
    try:
        text = "".join(_moduli_lines(path))
    except OSError:
        return {}
    return read_outcar_text(text) if TOTAL_HEADER in text else {}


def _inverse(c):
    """Inverse of a 6x6 matrix (Gauss-Jordan); None if singular."""
    n = 6
    a = [
        list(row) + [1.0 if i == j else 0.0 for j in range(n)]
        for i, row in enumerate(c)
    ]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r, c=col: abs(a[r][c]))
        if abs(a[pivot][col]) < 1e-12:
            return None
        a[col], a[pivot] = a[pivot], a[col]
        p = a[col][col]
        a[col] = [v / p for v in a[col]]
        for r in range(n):
            if r != col and a[r][col]:
                f = a[r][col]
                a[r] = [v - f * w for v, w in zip(a[r], a[col])]
    return [row[n:] for row in a]


def _symmetric(c):
    return [[0.5 * (c[i][j] + c[j][i]) for j in range(6)] for i in range(6)]


def _eigenvalues(c):
    """Eigenvalues of a symmetric 6x6 matrix (Jacobi rotations)."""
    a = [list(row) for row in _symmetric(c)]
    for _sweep in range(100):
        off = sum(a[i][j] ** 2 for i in range(6) for j in range(6) if i != j)
        if off < 1e-20:
            break
        for p in range(5):
            for q in range(p + 1, 6):
                if abs(a[p][q]) < 1e-30:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1 if theta >= 0 else -1) / (
                    abs(theta) + (theta * theta + 1) ** 0.5
                )
                cos = 1 / (t * t + 1) ** 0.5
                sin = t * cos
                for k in range(6):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = cos * akp - sin * akq, sin * akp + cos * akq
                for k in range(6):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = cos * apk - sin * aqk, sin * apk + cos * aqk
    return sorted(a[i][i] for i in range(6))


def moduli(c):
    """Bulk, shear and Young's moduli (GPa) and Poisson's ratio of the Voigt matrix *c*.

    Returns {"K_V", "K_R", "K_VRH", "G_V", "G_R", "G_VRH", "E", "nu",
    "A_U" (universal anisotropy), "eigenvalues", "stable"}; the Reuss
    values (and those built on them) are None when C is singular.
    """
    k_v = (c[0][0] + c[1][1] + c[2][2] + 2 * (c[0][1] + c[1][2] + c[0][2])) / 9.0
    g_v = (
        c[0][0]
        + c[1][1]
        + c[2][2]
        - (c[0][1] + c[1][2] + c[0][2])
        + 3 * (c[3][3] + c[4][4] + c[5][5])
    ) / 15.0
    eigen = _eigenvalues(c)
    out = {
        "K_V": k_v,
        "G_V": g_v,
        "K_R": None,
        "G_R": None,
        "K_VRH": None,
        "G_VRH": None,
        "E": None,
        "nu": None,
        "A_U": None,
        "eigenvalues": eigen,
        "stable": all(e > 0 for e in eigen),
    }
    s = _inverse(c)
    if s is None:
        return out
    k_r = 1.0 / (s[0][0] + s[1][1] + s[2][2] + 2 * (s[0][1] + s[1][2] + s[0][2]))
    g_r = 15.0 / (
        4 * (s[0][0] + s[1][1] + s[2][2])
        - 4 * (s[0][1] + s[1][2] + s[0][2])
        + 3 * (s[3][3] + s[4][4] + s[5][5])
    )
    k, g = (k_v + k_r) / 2, (g_v + g_r) / 2
    out.update(
        K_R=k_r,
        G_R=g_r,
        K_VRH=k,
        G_VRH=g,
        E=9 * k * g / (3 * k + g),
        nu=(3 * k - 2 * g) / (2 * (3 * k + g)),
        A_U=5 * g_v / g_r + k_v / k_r - 6,
    )
    return out


def matrix_text(c, digits=1):
    """The Voigt matrix as aligned text lines, one row per line."""
    width = 9 + digits
    return ["".join(f"{v:{width}.{digits}f}" for v in row) for row in c]
