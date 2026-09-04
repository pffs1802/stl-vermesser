#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
stl-vermesser — misst eine STL vollstaendig aus, damit sie exakt in CAD nachgebaut werden kann.

  python vermesser.py mess <datei.stl> [-o ordner]      Messbericht + SCAD-Geruest + Skizze
  python vermesser.py diff <original.stl> <nachbau.stl> [--prozent 99]   Abweichung pruefen

Erkennt: Bounding-Box, Volumen, Ebenen (mit exakten Umrissen aus Linien und Boegen),
Bohrungen/Zylinder (Durchmesser, Achse, Position, Tiefe, innen/aussen), Wandstaerken,
Z-Stufen, Symmetrie. Alle Masse in mm.
"""
import sys, os, math, json, argparse, shutil, subprocess
import numpy as np

try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import trimesh

ANG_TOL_DEG   = 1.0     # Normalen-Toleranz fuer "gleiche Ebene"
DIST_TOL      = 0.02    # mm, Ebenen-Abstands-Toleranz
MIN_PLANE_A   = 0.5     # mm^2, kleinere Ebenen nicht berichten
COLLINEAR_DEG = 0.6     # Knick darunter = gerade Linie
CIRC_RESID    = 0.08    # mm, max. Abweichung fuer "das ist ein Kreis"

R2 = lambda v: float(np.round(float(v), 2))
R3 = lambda v: float(np.round(float(v), 3))


def laden(pfad):
    m = trimesh.load_mesh(pfad, process=True)
    if isinstance(m, trimesh.Scene):
        m = trimesh.util.concatenate([g for g in m.geometry.values()])
    m.merge_vertices()
    try:
        m.fix_normals()
    except Exception:
        pass
    return m


def fit_kreis(pts):
    """Algebraischer Kreisfit (Kasa). pts Nx2 -> cx, cy, r, max_abw, rms."""
    x, y = pts[:, 0], pts[:, 1]
    A = np.c_[2 * x, 2 * y, np.ones(len(x))]
    b = x ** 2 + y ** 2
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    cx, cy = float(sol[0]), float(sol[1])
    r2 = sol[2] + cx ** 2 + cy ** 2
    if r2 <= 0:
        return cx, cy, 0.0, 1e9, 1e9
    r = math.sqrt(r2)
    d = np.abs(np.hypot(x - cx, y - cy) - r)
    return cx, cy, float(r), float(d.max()), float(np.sqrt((d ** 2).mean()))


def basis_zu(achse):
    a = np.asarray(achse, float)
    a = a / np.linalg.norm(a)
    tmp = np.array([0.0, 0.0, 1.0]) if abs(a[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(a, tmp); u /= np.linalg.norm(u)
    v = np.cross(a, u)
    return a, u, v


def ebenen_finden(mesh, erlaubt=None, min_area=MIN_PLANE_A):
    """Dreiecke zu planaren Flaechen gruppieren (nur innerhalb der Maske `erlaubt`)."""
    n = mesh.face_normals
    a = mesh.area_faces
    d = np.einsum("ij,ij->i", n, mesh.triangles_center)
    zulaessig = np.ones(len(a), dtype=bool) if erlaubt is None else np.asarray(erlaubt, bool)
    order = np.argsort(-np.where(zulaessig, a, -1.0))
    offen = zulaessig.copy()              # noch nicht als Seed verbraucht
    planar = np.zeros(len(a), dtype=bool) # gehoert zu einer berichteten Ebene
    cos_tol = math.cos(math.radians(ANG_TOL_DEG))
    ebenen = []
    for f in order:
        if not offen[f]:
            continue
        gleich = (n @ n[f] >= cos_tol) & (np.abs(d - d[f]) <= DIST_TOL) & offen
        idx = np.nonzero(gleich)[0]
        if len(idx) == 0:
            continue
        offen[idx] = False
        flaeche = float(a[idx].sum())
        if flaeche < min_area:
            continue   # zu klein: bleibt fuer die Zylindersuche uebrig
        planar[idx] = True
        nm = (n[idx] * a[idx, None]).sum(0)
        nm /= np.linalg.norm(nm)
        off = float((d[idx] * a[idx]).sum() / a[idx].sum())
        ebenen.append({"normale": nm, "offset": off, "flaeche": flaeche, "faces": idx})
    ebenen.sort(key=lambda e: -e["flaeche"])
    return ebenen, zulaessig & ~planar


def rand_loops(mesh, faces):
    """Randkanten einer Face-Gruppe zu geschlossenen Loops."""
    tri = mesh.faces[faces]
    kanten = {}
    for t in tri:
        for i in range(3):
            x, y = int(t[i]), int(t[(i + 1) % 3])
            key = (x, y) if x < y else (y, x)
            kanten[key] = kanten.get(key, 0) + 1
    rand = [k for k, c in kanten.items() if c == 1]
    if not rand:
        return []
    nach = {}
    for x, y in rand:
        nach.setdefault(x, []).append(y)
        nach.setdefault(y, []).append(x)
    offen = set(rand)
    loops = []
    while offen:
        a, b = offen.pop()
        loop = [a, b]
        prev, akt = a, b
        while True:
            kand = [w for w in nach.get(akt, [])
                    if w != prev and ((min(akt, w), max(akt, w)) in offen)]
            if not kand:
                break
            nxt = kand[0]
            offen.discard((min(akt, nxt), max(akt, nxt)))
            if nxt == loop[0]:
                break
            loop.append(nxt)
            prev, akt = akt, nxt
        if len(loop) >= 3:
            loops.append(loop)
    return loops


def flaeche_2d(p):
    x, y = p[:, 0], p[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def entferne_kollinear(p, grad=COLLINEAR_DEG):
    keep, n = [], len(p)
    for i in range(n):
        v1 = p[i] - p[i - 1]
        v2 = p[(i + 1) % n] - p[i]
        l1, l2 = np.linalg.norm(v1), np.linalg.norm(v2)
        if l1 < 1e-9 or l2 < 1e-9:
            continue
        cosw = float(np.clip(np.dot(v1, v2) / (l1 * l2), -1, 1))
        if math.degrees(math.acos(cosw)) > grad:
            keep.append(i)
    return p[keep] if len(keep) >= 3 else p


def kontur_elemente(p):
    """Polygon in Linien und Kreisboegen zerlegen (fuer den Nachbau lesbar)."""
    n = len(p)
    if n < 3:
        return []
    seg = [float(np.linalg.norm(p[(i + 1) % n] - p[i])) for i in range(n)]
    turn = []
    for i in range(n):
        v1 = p[i] - p[i - 1]
        v2 = p[(i + 1) % n] - p[i]
        kreuz = float(v1[0] * v2[1] - v1[1] * v2[0])
        turn.append(math.degrees(math.atan2(kreuz, float(np.dot(v1, v2)))))
    ist_bogen = [COLLINEAR_DEG < abs(t) < 46.0 for t in turn]
    used = np.zeros(n, dtype=bool)
    elemente = []
    i = 0
    while i < n:
        if ist_bogen[i]:
            j, vz = i, np.sign(turn[i])
            while j + 1 < n and ist_bogen[j + 1] and np.sign(turn[j + 1]) == vz:
                j += 1
            if j - i + 1 >= 3:
                lo = max(i - 1, 0)
                pts = p[lo:j + 2]
                cx, cy, r, mx, rms = fit_kreis(pts)
                if mx < max(CIRC_RESID, 0.03 * r) and r > 0.2:
                    span = sum(abs(t) for t in turn[i:j + 1])
                    elemente.append({"typ": "bogen", "r": R2(r), "winkel": R2(span),
                                     "mitte": [R2(cx), R2(cy)],
                                     "seite": "innen" if vz < 0 else "aussen"})
                    used[i:j + 1] = True
            i = j + 1
        else:
            i += 1
    for k in range(n):
        if not used[k] and seg[k] > 0.05:
            elemente.append({"typ": "linie", "laenge": R2(seg[k]),
                             "von": [R2(p[k][0]), R2(p[k][1])],
                             "bis": [R2(p[(k + 1) % n][0]), R2(p[(k + 1) % n][1])]})
    return elemente


# ------------------------------------------------------------ Zylinder / Bohrungen
def zylinder_finden(mesh, frei, ebenen):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    achsen = []
    for k in ([np.array([1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([0, 0, 1.0])] +
              [e["normale"] for e in ebenen[:12]]):
        k = np.asarray(k, float); k /= np.linalg.norm(k)
        if not any(abs(float(np.dot(k, a))) > 0.9998 for a in achsen):
            achsen.append(k)

    nrm = mesh.face_normals
    rest = set(np.nonzero(frei)[0].tolist())
    adj = mesh.face_adjacency
    gefunden = []

    for a in achsen:
        if not rest:
            break
        _, u, v = basis_zu(a)
        kand = np.array(sorted(i for i in rest if abs(float(np.dot(nrm[i], a))) < 0.02), dtype=int)
        if len(kand) < 4:
            continue
        pos = {int(f): i for i, f in enumerate(kand)}
        paare = [(pos[int(x)], pos[int(y)]) for x, y in adj
                 if int(x) in pos and int(y) in pos]
        if paare:
            r_, c_ = zip(*paare)
            g = coo_matrix((np.ones(len(r_)), (r_, c_)), shape=(len(kand), len(kand)))
        else:
            g = coo_matrix((len(kand), len(kand)))
        ncomp, label = connected_components(g, directed=False)
        for c in range(ncomp):
            fidx = kand[label == c]
            if len(fidx) < 4:
                continue
            vids = np.unique(mesh.faces[fidx])
            p = mesh.vertices[vids]
            p2 = np.c_[p @ u, p @ v]
            cx, cy, r, mx, rms = fit_kreis(p2)
            if r < 0.2 or mx > max(0.06, 0.02 * r):
                continue
            t = p @ a
            zentrum = cx * u + cy * v + float((t.min() + t.max()) / 2) * a
            mid = mesh.triangles_center[fidx]
            radial = np.c_[mid @ u - cx, mid @ v - cy]
            radial = radial / np.maximum(np.linalg.norm(radial, axis=1, keepdims=True), 1e-9)
            nr = np.c_[nrm[fidx] @ u, nrm[fidx] @ v]
            aussen = float(np.mean(np.einsum("ij,ij->i", nr, radial))) > 0
            # --- Plausibilitaet: echter Zylinderabschnitt oder Zufallsfit? ---
            if len(vids) < 8:
                continue
            tiefe = float(t.max() - t.min())
            if tiefe < 0.5:
                continue                                   # zu flach fuer eine Mantelflaeche
            w = np.sort(np.degrees(np.arctan2(p2[:, 1] - cy, p2[:, 0] - cx)))
            luecken = np.sort(np.diff(np.r_[w, w[0] + 360]))
            oeffnung = float(luecken[-1])
            zweitgroesste = float(luecken[-2]) if len(luecken) > 1 else 0.0
            if zweitgroesste > 30.0:
                continue     # Punkte klumpen (z.B. Umkreis eines Rechtecks) statt Bogen
            abdeckung = 360.0 - oeffnung if oeffnung > 6 else 360.0
            if abdeckung < 20.0:
                continue
            if r * (1 - math.cos(math.radians(min(abdeckung, 180) / 2))) < 0.05:
                continue     # Bogenhoehe unter 0,05 mm = in Wahrheit eine gerade Flaeche
            gefunden.append({
                "typ": "zapfen" if aussen else "bohrung",
                "d": R2(2 * r), "r": R2(r),
                "achse": [R3(a[0]), R3(a[1]), R3(a[2])],
                "mitte": [R2(zentrum[0]), R2(zentrum[1]), R2(zentrum[2])],
                "von": R2(float(t.min())), "bis": R2(float(t.max())),
                "tiefe": R2(tiefe),
                "abdeckung": R2(abdeckung),
                "voll": abdeckung > 350,
                "rundheit": R3(mx),
                "faces": len(fidx),
            })
            rest -= set(int(x) for x in fidx)
    gefunden = zylinder_mergen(gefunden)
    gefunden.sort(key=lambda z: (-z["d"], z["mitte"]))
    return gefunden, rest


def zylinder_mergen(zyl):
    """Fragmente derselben Bohrung (durch Zwischenflaechen getrennt) zusammenfassen."""
    out = []
    for z in zyl:
        a = np.array(z["achse"], float)
        c = np.array(z["mitte"], float)
        treffer = None
        for o in out:
            ao = np.array(o["achse"], float)
            if abs(float(np.dot(a, ao))) < 0.9995 or abs(o["d"] - z["d"]) > 0.05:
                continue
            dc = c - np.array(o["mitte"], float)
            quer = dc - float(np.dot(dc, ao)) * ao       # Abstand der Achslinien
            if float(np.linalg.norm(quer)) < 0.05 and o["typ"] == z["typ"]:
                treffer = o
                break
        if treffer is None:
            out.append(dict(z))
        else:
            treffer["von"] = R2(min(treffer["von"], z["von"]))
            treffer["bis"] = R2(max(treffer["bis"], z["bis"]))
            treffer["tiefe"] = R2(treffer["bis"] - treffer["von"])
            treffer["abdeckung"] = R2(max(treffer["abdeckung"], z["abdeckung"]))
            treffer["voll"] = treffer["abdeckung"] > 350
            treffer["faces"] += z["faces"]
            ao = np.array(treffer["achse"], float)
            m = np.array(treffer["mitte"], float)
            m = m - float(np.dot(m, ao)) * ao + (treffer["von"] + treffer["bis"]) / 2 * ao
            treffer["mitte"] = [R2(x) for x in m]
    return out


# ------------------------------------------------------------ Wandstaerke
def wandstaerken(mesh, n=1500):
    try:
        rng = np.random.default_rng(0)
        k = min(n, len(mesh.faces))
        idx = rng.choice(len(mesh.faces), k, replace=False)
        orig = mesh.triangles_center[idx] - mesh.face_normals[idx] * 1e-3
        dirs = -mesh.face_normals[idx]
        loc, rid, _ = mesh.ray.intersects_location(orig, dirs, multiple_hits=False)
        if len(loc) == 0:
            return None
        d = np.linalg.norm(loc - orig[rid], axis=1)
        d = d[(d > 0.05) & (d < mesh.extents.max())]
        if len(d) < 10:
            return None
        bins = np.arange(0, d.max() + 0.2, 0.1)
        h, _ = np.histogram(d, bins=bins)
        modus = float(bins[int(np.argmax(h))] + 0.05)
        return {"min": R2(np.percentile(d, 2)), "median": R2(np.median(d)),
                "haeufigste": R2(modus), "max": R2(np.percentile(d, 98)),
                "proben": int(len(d))}
    except Exception as e:
        return {"fehler": str(e)}


# ------------------------------------------------------------ Symmetrie
def symmetrie(mesh, n=2000):
    rng = np.random.default_rng(1)
    pts = mesh.sample(min(n, 4000))
    c = mesh.bounding_box.centroid
    out = {}
    for name, ax in (("YZ (Spiegel in X)", 0), ("XZ (Spiegel in Y)", 1), ("XY (Spiegel in Z)", 2)):
        q = pts.copy()
        q[:, ax] = 2 * c[ax] - q[:, ax]
        d = mesh.nearest.on_surface(q)[1]
        out[name] = {"max": R2(np.percentile(d, 99)), "mittel": R2(d.mean()),
                     "symmetrisch": bool(np.percentile(d, 99) < 0.05)}
    return out


# ------------------------------------------------------------ Analyse
def analysiere(mesh, pfad):
    bb = mesh.bounds
    ext = mesh.extents
    # Pass 1: Hauptebenen (gross genug, um Achsen und Grundform festzulegen)
    gross = max(MIN_PLANE_A, 0.004 * float(mesh.area))
    ebenen, frei = ebenen_finden(mesh, min_area=gross)
    # Pass 2: Zylinder/Bohrungen auf allem, was nicht Hauptebene ist
    zyl, rest = zylinder_finden(mesh, frei, ebenen)
    # Pass 3: kleine Restflaechen (Fasen, schmale Stege) sauber nachziehen
    if rest:
        maske = np.zeros(len(mesh.faces), dtype=bool)
        maske[sorted(rest)] = True
        klein, rest_maske = ebenen_finden(mesh, erlaubt=maske, min_area=MIN_PLANE_A)
        ebenen = sorted(ebenen + klein, key=lambda e: -e["flaeche"])
        rest = set(np.nonzero(rest_maske)[0].tolist())
    rest_flaeche = float(mesh.area_faces[sorted(rest)].sum()) if rest else 0.0

    e_out = []
    for e in ebenen[:40]:
        n_ = e["normale"]
        loops = rand_loops(mesh, e["faces"])
        _, u, v = basis_zu(n_)
        konturen = []
        for lp in loops:
            p = mesh.vertices[lp]
            p2 = np.c_[p @ u, p @ v]
            roh = len(p2)
            p2 = entferne_kollinear(p2)
            A = flaeche_2d(p2)
            konturen.append({"ecken": int(len(p2)), "ecken_roh": roh,
                             "flaeche": R2(abs(A)), "_vz": float(np.sign(A)),
                             "art": "aussen",
                             "punkte": [[R2(x), R2(y)] for x, y in p2],
                             "elemente": kontur_elemente(p2)})
        konturen.sort(key=lambda k: -k["flaeche"])
        # Umlaufrichtung der groessten Kontur = aussen, Gegenrichtung = Loch
        if konturen:
            vz = konturen[0]["_vz"]
            for k in konturen:
                k["art"] = "aussen" if k["_vz"] == vz else "loch"
                del k["_vz"]
        e_out.append({"normale": [R3(x) for x in n_], "offset": R2(e["offset"]),
                      "flaeche": R2(e["flaeche"]), "dreiecke": int(len(e["faces"])),
                      "konturen": konturen})

    # parallele Ebenenpaare = Dicken
    dicken = []
    for i in range(len(e_out)):
        for j in range(i + 1, len(e_out)):
            ni = np.array(e_out[i]["normale"]); nj = np.array(e_out[j]["normale"])
            if float(np.dot(ni, nj)) < -0.9998:
                dist = abs(e_out[i]["offset"] + e_out[j]["offset"])
                if dist > 0.05:
                    dicken.append({"dicke": R2(dist), "richtung": [R3(x) for x in ni],
                                   "flaeche_a": e_out[i]["flaeche"], "flaeche_b": e_out[j]["flaeche"]})
    dicken.sort(key=lambda d: -(d["flaeche_a"] + d["flaeche_b"]))

    z_ebenen = sorted({R2(e["offset"] * np.sign(e["normale"][2]))
                       for e in ebenen if abs(e["normale"][2]) > 0.999})

    return {
        "datei": os.path.basename(pfad),
        "dreiecke": int(len(mesh.faces)), "punkte": int(len(mesh.vertices)),
        "wasserdicht": bool(mesh.is_watertight),
        "koerper": int(mesh.body_count),
        "bbox": {"x": R2(ext[0]), "y": R2(ext[1]), "z": R2(ext[2]),
                 "min": [R2(v) for v in bb[0]], "max": [R2(v) for v in bb[1]]},
        "volumen": R2(mesh.volume) if mesh.is_watertight else None,
        "oberflaeche": R2(mesh.area),
        "schwerpunkt": [R2(v) for v in (mesh.center_mass if mesh.is_watertight else mesh.centroid)],
        "ebenen": e_out,
        "ebenen_gesamt": len(ebenen),
        "dicken": dicken[:12],
        "z_ebenen": z_ebenen,
        "zylinder": zyl,
        "rest_flaeche": R2(rest_flaeche),
        "rest_anteil": R2(100.0 * rest_flaeche / max(mesh.area, 1e-9)),
        "wand": wandstaerken(mesh),
        "symmetrie": symmetrie(mesh),
    }


# ------------------------------------------------------------ Bericht
def bericht(a):
    L = []
    P = L.append
    P(f"# Messbericht — {a['datei']}\n")
    b = a["bbox"]
    P(f"**Aussenmasse:** {b['x']} x {b['y']} x {b['z']} mm  ")
    P(f"**Lage im Raum:** min {b['min']} → max {b['max']}  ")
    P(f"**Volumen:** {a['volumen'] if a['volumen'] else 'n/a (nicht wasserdicht)'} mm³ · "
      f"**Oberflaeche:** {a['oberflaeche']} mm² · **Schwerpunkt:** {a['schwerpunkt']}  ")
    P(f"**Netz:** {a['dreiecke']} Dreiecke, {a['punkte']} Punkte, "
      f"{'wasserdicht' if a['wasserdicht'] else 'NICHT wasserdicht (!)'}, {a['koerper']} Koerper\n")
    P(f"**Erklaerte Geometrie:** {100 - a['rest_anteil']:.1f} % der Oberflaeche sind als Ebene "
      f"oder Zylinder erkannt. Rest (Freiform/Kugel/Kegel): {a['rest_anteil']} % "
      f"({a['rest_flaeche']} mm²).\n")

    if a["wand"] and "fehler" not in a["wand"]:
        w = a["wand"]
        P(f"**Wandstaerke:** haeufigster Wert **{w['haeufigste']} mm**, "
          f"Median {w['median']}, duennste Stelle {w['min']}, dickste {w['max']} "
          f"({w['proben']} Messstrahlen)\n")

    if a["dicken"]:
        P("## Dicken (parallele Flaechenpaare)\n")
        P("| Dicke mm | Richtung | Flaeche A mm² | Flaeche B mm² |")
        P("|---|---|---|---|")
        for d in a["dicken"]:
            P(f"| **{d['dicke']}** | {d['richtung']} | {d['flaeche_a']} | {d['flaeche_b']} |")
        P("")

    if a["z_ebenen"]:
        zs = a["z_ebenen"]
        stufen = [R2(zs[i + 1] - zs[i]) for i in range(len(zs) - 1)]
        P(f"## Waagerechte Ebenen (Z)\n\nHoehen: {zs}  \nStufen: {stufen}\n")

    if a["zylinder"]:
        P("## Bohrungen und Zylinder\n")
        P("| Art | Durchmesser mm | Mitte (x,y,z) | Achse | Tiefe mm | Bogen Grad | Rundheit mm |")
        P("|---|---|---|---|---|---|---|")
        for z in a["zylinder"]:
            if z["voll"]:
                art = "Bohrung" if z["typ"] == "bohrung" else "Zapfen"
            else:
                art = ("Innenradius R%s" if z["typ"] == "bohrung" else "Aussenradius R%s") % z["r"]
            P(f"| {art} | **{z['d']}** | {z['mitte']} | {z['achse']} | {z['tiefe']} | "
              f"{z['abdeckung']} | {z['rundheit']} |")
        P("")

    P(f"## Flaechen ({a['ebenen_gesamt']} Ebenen gesamt, groesste zuerst)\n")
    for i, e in enumerate(a["ebenen"][:12], 1):
        P(f"### Ebene {i} — Normale {e['normale']}, Abstand vom Nullpunkt {e['offset']} mm, "
          f"{e['flaeche']} mm²\n")
        for k in e["konturen"][:6]:
            P(f"- **{k['art']}**, {k['flaeche']} mm², {k['ecken']} Ecken "
              f"(aus {k['ecken_roh']} Netzpunkten)")
            lin = [x for x in k["elemente"] if x["typ"] == "linie"]
            bog = [x for x in k["elemente"] if x["typ"] == "bogen"]
            if bog:
                P("  - Boegen: " + ", ".join(f"R{x['r']} ({x['winkel']} Grad, {x['seite']})"
                                             for x in bog[:8]))
            if lin:
                P("  - Kanten: " + ", ".join(f"{x['laenge']}" for x in sorted(
                    lin, key=lambda q: -q["laenge"])[:10]) + " mm")
            if k["ecken"] <= 24:
                P("  - Eckpunkte (Ebenen-Koordinaten): " +
                  "; ".join(f"({x},{y})" for x, y in k["punkte"]))
        P("")

    P("## Symmetrie\n")
    for k, v in a["symmetrie"].items():
        P(f"- {k}: {'JA' if v['symmetrisch'] else 'nein'} (max. Abweichung {v['max']} mm)")
    P("")
    P("---")
    P("*Erzeugt von stl-vermesser. Nachbau danach gegenpruefen mit:*")
    P("`python vermesser.py diff original.stl nachbau.stl`")
    return "\n".join(L)


# ------------------------------------------------------------ SCAD-Geruest
def _ring(pts, prefix):
    return ", ".join("[%s, %s]" % (R2(x), R2(y)) for x, y in pts)


def scad_geruest(a, mesh):
    """Baut das Teil als Stapel echter Querschnitte entlang der besten Achse nach."""
    achsen = [np.array([1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([0, 0, 1.0])]
    namen = {0: "X", 1: "Y", 2: "Z"}
    best, bestA = achsen[2], -1.0
    for ax in achsen:
        A = sum(e["flaeche"] for e in a["ebenen"]
                if abs(float(np.dot(np.array(e["normale"], float), ax))) > 0.999)
        if A > bestA:
            bestA, best = A, ax
    ax = best
    achs_name = namen[int(np.argmax(np.abs(ax)))]

    t = mesh.vertices @ ax
    lo, hi = float(t.min()), float(t.max())
    hoehen = {R3(lo), R3(hi)}
    for e in a["ebenen"]:
        n_ = np.array(e["normale"], float)
        d = float(np.dot(n_, ax))
        if abs(d) > 0.999:
            h = R3(e["offset"] * d)
            if lo + 1e-4 < h < hi - 1e-4:
                hoehen.add(h)
    hoehen = sorted(hoehen)

    T = trimesh.geometry.plane_transform([0.0, 0.0, 0.0], ax)
    Tinv = np.linalg.inv(T)

    L = ["// Geruest aus %s — erzeugt von stl-vermesser." % a["datei"],
         "// Aufbau: %d Schicht(en) entlang %s, jede aus dem echten Querschnitt des Originals."
         % (len(hoehen) - 1, achs_name),
         "// Alle Zahlen sind GEMESSEN. Fuer eine eigene CAD auf Konstruktionsmasse runden,",
         "// Punktzuege durch square()/circle()/offset() ersetzen und Masse benennen.",
         "// Aussenmasse Original: %s x %s x %s mm"
         % (a["bbox"]["x"], a["bbox"]["y"], a["bbox"]["z"]),
         "$fn = 120;", ""]
    Mtxt = "[" + ",".join("[" + ",".join("%.6f" % Tinv[r][c] for c in range(4)) + "]"
                          for r in range(4)) + "]"
    L += ["multmatrix(%s)" % Mtxt, "union() {"]

    leer = True
    for k in range(len(hoehen) - 1):
        h0, h1 = hoehen[k], hoehen[k + 1]
        dh = R3(h1 - h0)
        if dh <= 0.001:
            continue
        try:
            sec = mesh.section(plane_origin=ax * ((h0 + h1) / 2.0), plane_normal=ax)
            if sec is None:
                continue
            flach, _ = sec.to_2D(to_2D=T)
            polys = list(flach.polygons_full)
        except Exception as ex:
            L.append("  // Schicht %s..%s konnte nicht geschnitten werden: %s" % (h0, h1, ex))
            continue
        if not polys:
            continue
        leer = False
        L.append("  // ---- Schicht %s: %s bis %s mm (%s mm hoch), %d Umriss(e)"
                 % (achs_name, h0, h1, dh, len(polys)))
        for poly in polys:
            poly = poly.simplify(0.002, preserve_topology=True)
            aussen = list(poly.exterior.coords)[:-1]
            ringe = [aussen] + [list(r.coords)[:-1] for r in poly.interiors]
            punkte, pfade, idx = [], [], 0
            for r in ringe:
                pfade.append(list(range(idx, idx + len(r))))
                punkte.extend(r)
                idx += len(r)
            L.append("  translate([0, 0, %s]) linear_extrude(height = %s)" % (h0, dh))
            L.append("    polygon(points = [%s]," % _ring(punkte, ""))
            L.append("            paths = [%s]);"
                     % ", ".join("[" + ",".join(str(i) for i in pf) + "]" for pf in pfade))
    L.append("}")
    if leer:
        L.append("// ACHTUNG: keine Querschnitte gefunden — Teil pruefen.")

    quer = [z for z in a["zylinder"]
            if abs(float(np.dot(np.array(z["achse"], float), ax))) < 0.99]
    if quer:
        L += ["", "// --- Zylinder quer zur Aufbaurichtung -------------------------------",
              "// Diese Rundungen stecken oben nur als Treppe in den Schichten.",
              "// Zeile aktivieren und den Bereich aus der Schicht herausnehmen (difference),",
              "// dann sitzt die Rundung exakt:"]
        for z in quer:
            azz = np.array(z["achse"], float)
            c = np.array(z["mitte"], float)
            start = c - azz * (z["tiefe"] / 2.0)
            ry = math.degrees(math.acos(max(-1.0, min(1.0, float(azz[2])))))
            rz = math.degrees(math.atan2(float(azz[1]), float(azz[0])))
            L.append("// %s: translate([%s, %s, %s]) rotate([0, %s, %s]) cylinder(d = %s, h = %s);"
                     % ("Bohrung (abziehen)" if z["typ"] == "bohrung" else "Zapfen (dazu)",
                        R2(start[0]), R2(start[1]), R2(start[2]), R2(ry), R2(rz),
                        z["d"], z["tiefe"]))
    return chr(10).join(L) + chr(10)


# ------------------------------------------------------------ Skizze
def skizze(a, mesh, ziel):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 7))
    e = a["ebenen"][0] if a["ebenen"] else None
    if e:
        n_ = np.array(e["normale"], float)
        _, u, v = basis_zu(n_)
        gross = max(a["bbox"]["x"], a["bbox"]["y"], a["bbox"]["z"])
        for k in e["konturen"][:20]:
            p = np.array(k["punkte"], float)
            p = np.vstack([p, p[0]])
            ax1.plot(p[:, 0], p[:, 1], "-", lw=2 if k["art"] == "aussen" else 1.2,
                     color="#222222" if k["art"] == "aussen" else "#cc3333")
            if k["art"] == "aussen":
                for i in range(len(p) - 1):
                    m = (p[i] + p[i + 1]) / 2
                    ln = float(np.linalg.norm(p[i + 1] - p[i]))
                    if ln > max(2.0, 0.06 * gross):
                        ax1.annotate(f"{ln:.2f}", m, fontsize=7, color="#0066cc",
                                     ha="center", va="center")
        for z in a["zylinder"]:
            if abs(float(np.dot(np.array(z["achse"], float), n_))) > 0.99:
                c = np.array(z["mitte"], float)
                cc = (float(c @ u), float(c @ v))
                ax1.add_patch(Circle(cc, z["r"], fill=False, ec="#cc3333", lw=1.2, ls="--"))
                ax1.annotate("D%s\n(%.2f, %.2f)" % (z["d"], cc[0], cc[1]), cc, fontsize=7,
                             color="#cc3333", ha="center", va="center")
        alle = np.vstack([np.array(k["punkte"], float) for k in e["konturen"][:20]])
        du = float(alle[:, 0].max() - alle[:, 0].min())
        dv = float(alle[:, 1].max() - alle[:, 1].min())
        ax1.annotate("", (alle[:, 0].min(), alle[:, 1].min() - 0.08 * dv),
                     xytext=(alle[:, 0].max(), alle[:, 1].min() - 0.08 * dv),
                     arrowprops=dict(arrowstyle="<->", color="#0066cc", lw=1))
        ax1.text(float(alle[:, 0].mean()), alle[:, 1].min() - 0.13 * dv, "%.2f" % du,
                 color="#0066cc", ha="center", fontsize=9)
        ax1.annotate("", (alle[:, 0].min() - 0.08 * du, alle[:, 1].min()),
                     xytext=(alle[:, 0].min() - 0.08 * du, alle[:, 1].max()),
                     arrowprops=dict(arrowstyle="<->", color="#0066cc", lw=1))
        ax1.text(alle[:, 0].min() - 0.11 * du, float(alle[:, 1].mean()), "%.2f" % dv,
                 color="#0066cc", va="center", ha="right", rotation=90, fontsize=9)
        ax1.set_title("Draufsicht auf groesste Flaeche (%s mm2)\nNormale %s"
                      % (e["flaeche"], e["normale"]))
        ax1.set_xlim(alle[:, 0].min() - 0.20 * du, alle[:, 0].max() + 0.08 * du)
        ax1.set_ylim(alle[:, 1].min() - 0.20 * dv, alle[:, 1].max() + 0.08 * dv)
        ax1.set_aspect("equal")
        ax1.grid(alpha=.3)
        ax1.set_xlabel("u [mm]")
        ax1.set_ylabel("v [mm]")

    vtx = mesh.vertices
    ax2.plot(vtx[:, 0], vtx[:, 2], ".", ms=1, color="#999999", alpha=.5)
    for z in a["z_ebenen"]:
        ax2.axhline(z, color="#0066cc", lw=.8, ls="--")
        ax2.annotate("Z=%s" % z, (float(vtx[:, 0].min()), z), fontsize=7,
                     color="#0066cc", va="bottom")
    ax2.set_title("Seitenansicht XZ — Bauraum %s x %s x %s mm"
                  % (a["bbox"]["x"], a["bbox"]["y"], a["bbox"]["z"]))
    ax2.set_aspect("equal")
    ax2.grid(alpha=.3)
    ax2.set_xlabel("X [mm]")
    ax2.set_ylabel("Z [mm]")
    fig.suptitle(a["datei"], fontsize=13)
    fig.tight_layout()
    fig.savefig(ziel, dpi=140)
    plt.close(fig)


# ------------------------------------------------------------ Vergleich
def vergleich(pfad_a, pfad_b, n=40000):
    ma, mb = laden(pfad_a), laden(pfad_b)
    pa = ma.sample(n)
    pb = mb.sample(n)
    da = mb.nearest.on_surface(pa)[1]
    db = ma.nearest.on_surface(pb)[1]
    d = np.r_[da, db]
    worst = np.argsort(-da)[:6]
    print("")
    print("Original : %s" % os.path.basename(pfad_a))
    print("Nachbau  : %s" % os.path.basename(pfad_b))
    print("")
    print("  Aussenmasse Original: %s" % [R2(x) for x in ma.extents])
    print("  Aussenmasse Nachbau : %s" % [R2(x) for x in mb.extents])
    if ma.is_watertight and mb.is_watertight:
        va, vb = ma.volume, mb.volume
        print("  Volumen: %s vs %s mm3  (Abweichung %s %%)" % (R2(va), R2(vb), R2(100 * (vb - va) / va)))
    print("")
    print("  Abweichung ueber %d Messpunkte (beidseitig gemessen):" % len(d))
    print("    Mittel  : %.4f mm" % np.mean(d))
    print("    99 %%    : %.4f mm" % np.percentile(d, 99))
    print("    99,9 %%  : %.4f mm" % np.percentile(d, 99.9))
    print("    Maximum : %.4f mm" % d.max())
    mx = float(d.max())
    urteil = ("PERFEKT — im Rahmen der Netzaufloesung identisch" if mx < 0.02 else
              "SEHR GUT — unter Druckgenauigkeit, praktisch identisch" if mx < 0.10 else
              "GUT — Restabweichung sichtbar, aber funktionsgleich" if mx < 0.30 else
              "ABWEICHEND — hier fehlt noch Geometrie")
    print("")
    print("  Urteil: %s" % urteil)
    if mx >= 0.02:
        print("")
        print("  Groesste Abweichungen (Koordinaten im Original):")
        for i in worst:
            print("    %s  ->  %.3f mm" % ([R2(x) for x in pa[i]], da[i]))
    return mx


# ------------------------------------------------------------ OpenSCAD
def finde_openscad():
    kand = [shutil.which("openscad"),
            r"C:/Program Files/OpenSCAD/openscad.exe",
            r"C:/Program Files/OpenSCAD (Nightly)/openscad.exe",
            r"C:/Program Files (x86)/OpenSCAD/openscad.exe",
            "/usr/bin/openscad", "/usr/local/bin/openscad"]
    for k in kand:
        if k and os.path.exists(k):
            return k
    return None


def geruest_bauen(scad_pfad, stl_pfad):
    """Rendert das Geruest zu einer STL. Liefert (ok, meldung)."""
    exe = finde_openscad()
    if not exe:
        return False, "OpenSCAD nicht gefunden - Geruest bitte selbst rendern"
    try:
        r = subprocess.run([exe, "-o", stl_pfad, scad_pfad],
                           capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        return False, "OpenSCAD hat abgebrochen (ueber 15 Minuten)"
    if os.path.exists(stl_pfad) and os.path.getsize(stl_pfad) > 200:
        return True, exe
    return False, (r.stderr or r.stdout or "unbekannter Fehler")[-400:]


# ------------------------------------------------------------ CLI
def main():
    ap = argparse.ArgumentParser(description="STL exakt ausmessen fuer den CAD-Nachbau")
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("mess", help="STL vermessen")
    m.add_argument("stl")
    m.add_argument("-o", "--out", default=None, help="Ausgabeordner (Default: neben der STL)")
    m.add_argument("--keine-skizze", action="store_true")
    m.add_argument("--kein-nachbau", action="store_true",
                   help="Geruest nicht rendern und nicht gegenpruefen")
    d = sub.add_parser("diff", help="Original gegen Nachbau pruefen")
    d.add_argument("original")
    d.add_argument("nachbau")
    d.add_argument("-n", type=int, default=40000)
    args = ap.parse_args()

    if args.cmd == "diff":
        sys.exit(0 if vergleich(args.original, args.nachbau, args.n) < 0.10 else 1)

    pfad = os.path.abspath(args.stl)
    out = os.path.abspath(args.out) if args.out else os.path.dirname(pfad)
    os.makedirs(out, exist_ok=True)
    stem = os.path.splitext(os.path.basename(pfad))[0]
    print("Lade %s ..." % pfad)
    mesh = laden(pfad)
    print("  %d Dreiecke — messe ..." % len(mesh.faces))
    a = analysiere(mesh, pfad)

    p_md = os.path.join(out, stem + "_MESSBERICHT.md")
    p_js = os.path.join(out, stem + "_MASSE.json")
    p_sc = os.path.join(out, stem + "_GERUEST.scad")
    with open(p_md, "w", encoding="utf-8") as f:
        f.write(bericht(a))
    with open(p_js, "w", encoding="utf-8") as f:
        f.write(json.dumps(a, indent=1, ensure_ascii=False))
    with open(p_sc, "w", encoding="utf-8") as f:
        f.write(scad_geruest(a, mesh))
    print("  Bericht : %s" % p_md)
    print("  Rohmasse: %s" % p_js)
    print("  Geruest : %s" % p_sc)
    if not args.keine_skizze:
        p_png = os.path.join(out, stem + "_SKIZZE.png")
        try:
            skizze(a, mesh, p_png)
            print("  Skizze  : %s" % p_png)
        except Exception as ex:
            print("  Skizze fehlgeschlagen: %s" % ex)
    if not args.kein_nachbau:
        p_stl = os.path.join(out, stem + "_NACHBAU.stl")
        print("")
        print("  Rendere das Geruest und pruefe es gegen das Original ...")
        ok, info = geruest_bauen(p_sc, p_stl)
        if ok:
            print("  Nachbau : %s" % p_stl)
            try:
                vergleich(pfad, p_stl, 20000)
            except Exception as ex:
                print("  Vergleich fehlgeschlagen: %s" % ex)
        else:
            print("  Kein Nachbau: %s" % info)

    print("")
    print("  %s x %s x %s mm · %d Zylinder/Bohrungen · %d Ebenen · %.1f %% Geometrie erklaert"
          % (a["bbox"]["x"], a["bbox"]["y"], a["bbox"]["z"], len(a["zylinder"]),
             a["ebenen_gesamt"], 100 - a["rest_anteil"]))


if __name__ == "__main__":
    main()
