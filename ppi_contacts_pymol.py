"""PPI Contact Map — PyMOL Plugin

Visualizes inter-chain contacts as an interactive D3.js + 3Dmol.js HTML page.
H-bonds are detected via PyMOL's built-in find_pairs(mode=2).

No external dependencies beyond a standard PyMOL installation.

Installation
------------
PyMOL Plugin Manager → Install New Plugin → choose this file.

Or from the PyMOL command line:
    run /path/to/ppi_contacts_pymol.py

Then: Plugin > PPI Contacts
"""

# ---------------------------------------------------------------------------
# PyMOL plugin entry point
# ---------------------------------------------------------------------------

def __init_plugin__(app=None):
    try:
        from pymol.plugins import addmenuitemqt
        addmenuitemqt("PPI Contacts", _open_dialog)
    except Exception:
        from pymol import plugins
        plugins.addmenuitem("PPI Contacts", _open_dialog)


_active_dialog = None  # prevent GC


def _open_dialog():
    global _active_dialog
    from pymol.Qt import QtWidgets
    if QtWidgets.QApplication.instance() is None:
        return
    _active_dialog = _PPIContactsDialog()
    _active_dialog.show()


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

_AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # Common variants
    "HSD": "H", "HSE": "H", "HSP": "H", "HID": "H", "HIE": "H", "HIP": "H",
    "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y",
}

_BACKBONE = {"N", "CA", "C", "O", "OXT"}

_AA_CLASS = {
    "K": "pos", "R": "pos", "H": "pos",
    "D": "neg", "E": "neg",
    "S": "polar", "T": "polar", "N": "polar", "Q": "polar", "C": "polar",
    "F": "aromatic", "Y": "aromatic", "W": "aromatic",
    "A": "hydrophobic", "V": "hydrophobic", "I": "hydrophobic",
    "L": "hydrophobic", "M": "hydrophobic", "P": "hydrophobic",
    "G": "hydrophobic",
}

_CLASS_COLOR = {
    "pos": "#4C78A8", "neg": "#E45756", "polar": "#72B7B2",
    "hydrophobic": "#54A24B", "aromatic": "#F58518", "other": "#9D9D9D",
}

_CHAIN_SHAPES = ["square", "circle", "triangle", "diamond", "star", "cross"]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _aa1(resn):
    return _AA3TO1.get(resn.upper(), "X")


def _is_heavy(atom):
    """True if atom is not hydrogen."""
    name = atom.name.strip()
    elem = getattr(atom, "elem", "").strip().upper()
    return elem != "H" and not (name.startswith("H") and (len(name) == 1 or not name[1].isdigit() or name[0] == "H"))


def _dist_sq(a1, a2):
    dx = a1.coord[0] - a2.coord[0]
    dy = a1.coord[1] - a2.coord[1]
    dz = a1.coord[2] - a2.coord[2]
    return dx * dx + dy * dy + dz * dz


def _atom_node(atom):
    """Build node ID 'CHAIN:AA_RESNUM[icode]' from a chempy Atom."""
    aa = _aa1(atom.resn)
    icode = getattr(atom, "ins_code", "")
    if icode:
        icode = icode.strip()
    return f"{atom.chain}:{aa}{atom.resi}{icode}"


def _get_residues(model, chain_id):
    """Return list of residue dicts for one chain, heavy atoms only.

    Each dict: {resi, resn, icode, aa, node_id, atoms: [chempy.Atom]}
    """
    by_res = {}
    for atom in model.atom:
        if atom.chain != chain_id:
            continue
        if atom.resn.upper() not in _AA3TO1:
            continue
        if not _is_heavy(atom):
            continue
        icode = getattr(atom, "ins_code", "").strip()
        key = (atom.resi, icode)
        if key not in by_res:
            aa = _aa1(atom.resn)
            node = f"{chain_id}:{aa}{atom.resi}{icode}"
            by_res[key] = {
                "resi": int(atom.resi) if atom.resi.lstrip("-").isdigit() else 0,
                "resi_str": atom.resi,
                "resn": atom.resn.upper(),
                "icode": icode,
                "aa": aa,
                "node": node,
                "chain": chain_id,
                "atoms": [],
            }
        by_res[key]["atoms"].append(atom)
    return list(by_res.values())


# ---------------------------------------------------------------------------
# Contact detection
# ---------------------------------------------------------------------------

def _contact_class(a1_name, a2_name):
    b1 = a1_name in _BACKBONE
    b2 = a2_name in _BACKBONE
    if b1 and b2:
        return "bb-bb"
    if b1 ^ b2:
        return "bb-sc"
    return "sc-sc"


def _compute_contacts(model, chain1, chain2, cutoff):
    """Compute inter-chain contacts. Returns list of contact dicts."""
    cutoff_sq = cutoff * cutoff
    res1 = _get_residues(model, chain1)
    res2 = _get_residues(model, chain2)

    # Flatten chain2 atoms for fast iteration
    chain2_atoms = [(a, r) for r in res2 for a in r["atoms"]]

    contacts = []
    seen = set()

    for r1 in res1:
        for a1 in r1["atoms"]:
            for a2, r2 in chain2_atoms:
                dsq = _dist_sq(a1, a2)
                if dsq > cutoff_sq:
                    continue
                pair_key = (r1["node"], r2["node"])
                if pair_key in seen:
                    # Update if closer
                    for c in contacts:
                        if (c["node1"], c["node2"]) == pair_key:
                            if dsq < c["_dsq"]:
                                c["dmin"] = round(dsq ** 0.5, 2)
                                c["_dsq"] = dsq
                                c["min_atom1"] = a1.name
                                c["min_atom2"] = a2.name
                                c["contact_class"] = _contact_class(a1.name, a2.name)
                            break
                else:
                    seen.add(pair_key)
                    contacts.append({
                        "node1": r1["node"], "chain1": chain1,
                        "aa1": r1["aa"], "res1": r1["resi"], "icode1": r1["icode"],
                        "node2": r2["node"], "chain2": chain2,
                        "aa2": r2["aa"], "res2": r2["resi"], "icode2": r2["icode"],
                        "dmin": round(dsq ** 0.5, 2),
                        "min_atom1": a1.name, "min_atom2": a2.name,
                        "contact_class": _contact_class(a1.name, a2.name),
                        "hbond_dir": "", "hbond_dist": None,
                        "_dsq": dsq,
                    })

    # Clean up internal key
    for c in contacts:
        del c["_dsq"]

    contacts.sort(key=lambda c: (c["res1"], c["res2"], c["dmin"]))
    return contacts


def _compute_all_contacts(model, chains, cutoff):
    contacts = []
    for i, c1 in enumerate(chains):
        for c2 in chains[i + 1:]:
            contacts.extend(_compute_contacts(model, c1, c2, cutoff))
    return contacts


# ---------------------------------------------------------------------------
# H-bond detection from contact data (no find_pairs / no H atoms needed)
# ---------------------------------------------------------------------------

def _detect_hbonds(contacts, hbond_cutoff):
    """Flag contacts as H-bonds based on heavy-atom N/O proximity.

    Criterion: both minimum-distance atoms are N or O (by first character of
    atom name) AND distance ≤ hbond_cutoff.  This matches PyMOL's
    "Find Polar Contacts" behavior for structures without explicit H atoms.

    Direction heuristic:
      N···O  → N is donor (A_to_B if N is on node1, else B_to_A)
      O···O or N···N → default A_to_B
    """
    hbond_pairs = []
    for c in contacts:
        if c["dmin"] > hbond_cutoff:
            continue
        a1, a2 = c["min_atom1"], c["min_atom2"]
        if a1[0] not in ("N", "O") or a2[0] not in ("N", "O"):
            continue
        # Direction: N is the donor
        if a1[0] == "N" and a2[0] == "O":
            direction = "A_to_B"
        elif a2[0] == "N" and a1[0] == "O":
            direction = "B_to_A"
        else:
            direction = "A_to_B"   # N-N or O-O: arbitrary
        donor    = c["node1"] if direction == "A_to_B" else c["node2"]
        acceptor = c["node2"] if direction == "A_to_B" else c["node1"]
        hbond_pairs.append((donor, acceptor, c["dmin"]))
    return hbond_pairs


def _apply_hbond_results(contacts, hbond_pairs):
    """Fill hbond_dir / hbond_dist into contact dicts in-place."""
    if not hbond_pairs:
        return
    # Build map: frozenset({n1, n2}) -> (donor, acceptor, dist) — keep shortest
    hb_map = {}
    for donor, acceptor, dist in hbond_pairs:
        key = frozenset({donor, acceptor})
        if key not in hb_map or dist < hb_map[key][2]:
            hb_map[key] = (donor, acceptor, dist)
    for c in contacts:
        key = frozenset({c["node1"], c["node2"]})
        if key in hb_map:
            donor, acceptor, dist = hb_map[key]
            c["hbond_dir"] = "A_to_B" if donor == c["node1"] else "B_to_A"
            c["hbond_dist"] = dist


# ---------------------------------------------------------------------------
# Graph data
# ---------------------------------------------------------------------------

def _contacts_to_graph_data(contacts, chains):
    chain_shape = {c: _CHAIN_SHAPES[i % len(_CHAIN_SHAPES)] for i, c in enumerate(chains)}
    nodes = {}
    for c in contacts:
        for prefix in ("1", "2"):
            nid = c[f"node{prefix}"]
            if nid not in nodes:
                aa = c[f"aa{prefix}"]
                ch = c[f"chain{prefix}"]
                cls = _AA_CLASS.get(aa, "other")
                nodes[nid] = {
                    "id": nid, "chain": ch, "aa": aa,
                    "resnum": c[f"res{prefix}"],
                    "icode": c[f"icode{prefix}"],
                    "cls": cls,
                    "color": _CLASS_COLOR.get(cls, _CLASS_COLOR["other"]),
                    "shape": chain_shape.get(ch, "circle"),
                }
    edges = []
    for c in contacts:
        edge = {
            "source": c["node1"], "target": c["node2"],
            "contact_class": c["contact_class"],
            "dmin": c["dmin"],
            "hbond_dir": c["hbond_dir"],
            "hbond_dist": c["hbond_dist"],
        }
        if c["contact_class"] == "bb-sc":
            edge["bb_node"] = c["node1"] if c["min_atom1"] in _BACKBONE else c["node2"]
        edges.append(edge)
    return {"nodes": list(nodes.values()), "edges": edges, "chains": chains}


def _extract_chain_sequences(model, chains):
    result = {}
    for chain_id in chains:
        by_res = {}
        for atom in model.atom:
            if atom.chain != chain_id:
                continue
            if atom.resn.upper() not in _AA3TO1:
                continue
            resi = atom.resi
            if resi not in by_res:
                by_res[resi] = {
                    "resi": int(resi) if resi.lstrip("-").isdigit() else 0,
                    "aa": _aa1(atom.resn),
                }
        if by_res:
            result[chain_id] = sorted(by_res.values(), key=lambda r: r["resi"])
    return result


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------


def _run_analysis(obj_name, chains, contact_cutoff, hbond_cutoff, status_cb=None):
    import os
    import tempfile
    from pymol import cmd

    def status(msg):
        if status_cb:
            status_cb(msg)

    # 1. Get PyMOL model (atoms with coordinates)
    status("Loading structure…")
    model = cmd.get_model(obj_name)

    # 2. Compute heavy-atom contacts
    status("Computing contacts…")
    contacts = _compute_all_contacts(model, chains, contact_cutoff)
    if not contacts:
        raise RuntimeError(
            f"No contacts found between chains {chains} within {contact_cutoff} Å."
        )

    # 3. Detect H-bonds from contact data (N/O proximity, no H atoms needed)
    status("Detecting H-bonds…")
    hbond_pairs = _detect_hbonds(contacts, hbond_cutoff)

    # 4. Apply H-bonds into contact list
    _apply_hbond_results(contacts, hbond_pairs)

    # 5. Build graph data
    status("Building graph…")
    graph_data = _contacts_to_graph_data(contacts, chains)

    # 6. Show embedded matplotlib panel
    status("Rendering…")
    _show_contact_panel(graph_data, obj_name, chains)


# ---------------------------------------------------------------------------
# Qt dialog (PyMOL 2.x — does not block the event loop)
# ---------------------------------------------------------------------------

class _PPIContactsDialog:
    """Modeless Qt control panel. Uses PyMOL's own Qt event loop — no freezing."""

    def __init__(self):
        from pymol.Qt import QtWidgets, QtCore

        win = QtWidgets.QDialog()
        win.setWindowTitle("PPI Contacts")
        win.setMinimumWidth(300)
        self.win = win

        layout = QtWidgets.QVBoxLayout(win)
        layout.setSpacing(6)
        layout.setContentsMargins(10, 10, 10, 10)

        # --- Object selector ---
        row0 = QtWidgets.QHBoxLayout()
        row0.addWidget(QtWidgets.QLabel("Object:"))
        self.obj_combo = QtWidgets.QComboBox()
        self.obj_combo.setMinimumWidth(160)
        row0.addWidget(self.obj_combo, 1)
        refresh_btn = QtWidgets.QPushButton("\u21ba")
        refresh_btn.setFixedWidth(28)
        refresh_btn.clicked.connect(self._refresh_objects)
        row0.addWidget(refresh_btn)
        layout.addLayout(row0)
        self.obj_combo.currentIndexChanged.connect(self._populate_chains)

        # --- Chain selector ---
        layout.addWidget(QtWidgets.QLabel("Chains (select \u22652):"))
        self.chain_list = QtWidgets.QListWidget()
        try:
            self.chain_list.setSelectionMode(
                QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection
            )
        except AttributeError:
            self.chain_list.setSelectionMode(
                QtWidgets.QAbstractItemView.ExtendedSelection
            )
        self.chain_list.setMaximumHeight(110)
        layout.addWidget(self.chain_list)

        # --- Cutoffs ---
        form = QtWidgets.QFormLayout()
        form.setSpacing(4)

        self.contact_spin = QtWidgets.QDoubleSpinBox()
        self.contact_spin.setRange(2.0, 10.0)
        self.contact_spin.setSingleStep(0.5)
        self.contact_spin.setValue(4.0)
        self.contact_spin.setSuffix(" \u00c5")
        form.addRow("Contact cutoff:", self.contact_spin)

        self.hbond_spin = QtWidgets.QDoubleSpinBox()
        self.hbond_spin.setRange(2.0, 5.0)
        self.hbond_spin.setSingleStep(0.1)
        self.hbond_spin.setValue(3.5)
        self.hbond_spin.setSuffix(" \u00c5")
        form.addRow("H-bond cutoff:", self.hbond_spin)
        layout.addLayout(form)

        # --- Separator ---
        sep = QtWidgets.QFrame()
        try:
            sep.setFrameShape(QtWidgets.QFrame.Shape.HLine)
            sep.setFrameShadow(QtWidgets.QFrame.Shadow.Sunken)
        except AttributeError:
            sep.setFrameShape(QtWidgets.QFrame.HLine)
            sep.setFrameShadow(QtWidgets.QFrame.Sunken)
        layout.addWidget(sep)

        # --- Compute button ---
        self.compute_btn = QtWidgets.QPushButton("Compute Contacts")
        self.compute_btn.setStyleSheet(
            "QPushButton { background: #4682B4; color: white; "
            "font-weight: bold; padding: 6px; border-radius: 4px; }"
            "QPushButton:hover { background: #356090; }"
        )
        self.compute_btn.clicked.connect(self._on_compute)
        layout.addWidget(self.compute_btn)

        # --- Status ---
        self.status_label = QtWidgets.QLabel("")
        self.status_label.setStyleSheet("color: #555; font-size: 11px;")
        self.status_label.setWordWrap(True)
        layout.addWidget(self.status_label)

        self._refresh_objects()

    def _set_status(self, msg):
        from pymol.Qt import QtWidgets
        self.status_label.setText(msg)
        QtWidgets.QApplication.processEvents()

    def _refresh_objects(self):
        from pymol import cmd
        names = cmd.get_names("objects") or []
        current = self.obj_combo.currentText()
        self.obj_combo.blockSignals(True)
        self.obj_combo.clear()
        self.obj_combo.addItems(names)
        if current in names:
            self.obj_combo.setCurrentText(current)
        self.obj_combo.blockSignals(False)
        self._populate_chains()

    def _populate_chains(self):
        from pymol import cmd
        obj = self.obj_combo.currentText()
        self.chain_list.clear()
        if not obj:
            return
        chains = sorted(cmd.get_chains(obj) or [])
        for ch in chains:
            self.chain_list.addItem(ch)
        if len(chains) <= 6:
            self.chain_list.selectAll()

    def _on_compute(self):
        from pymol.Qt import QtWidgets
        obj = self.obj_combo.currentText()
        if not obj:
            QtWidgets.QMessageBox.critical(self.win, "Error", "No object selected.")
            return
        chains = [item.text() for item in self.chain_list.selectedItems()]
        if len(chains) < 2:
            QtWidgets.QMessageBox.critical(self.win, "Error", "Select at least 2 chains.")
            return

        self.compute_btn.setEnabled(False)
        self._set_status("Working\u2026")
        try:
            _run_analysis(
                obj, chains,
                self.contact_spin.value(),
                self.hbond_spin.value(),
                status_cb=self._set_status,
            )
            self._set_status("Done.")
        except Exception as e:
            QtWidgets.QMessageBox.critical(self.win, "Error", str(e))
            self._set_status(f"Error: {e}")
        finally:
            self.compute_btn.setEnabled(True)

    def show(self):
        self.win.show()
        self.win.raise_()
        self.win.activateWindow()



# ---------------------------------------------------------------------------
# Spring layout (numpy, no networkx)
# ---------------------------------------------------------------------------

def _spring_layout(node_ids, edges, iterations=300, gravity=0.12):
    """Fruchterman-Reingold with centering gravity and random initialisation.

    Random start breaks symmetric traps (square/ring patterns).
    gravity: strength of pull toward (0.5, 0.5).
    """
    import numpy as np
    n = len(node_ids)
    if n == 0:
        return {}
    if n == 1:
        return {node_ids[0]: (0.5, 0.5)}

    idx = {nid: i for i, nid in enumerate(node_ids)}
    # Random start near centre — avoids symmetric local minima
    rng = np.random.default_rng(42)
    pos = rng.uniform(0.25, 0.75, (n, 2))
    k = np.sqrt(0.5 / n)
    adj = [(idx[u], idx[v]) for (u, v) in edges if u in idx and v in idx]
    center = np.array([0.5, 0.5])

    for t in range(iterations):
        temp = 0.12 * (1.0 - t / iterations) ** 1.5
        diff = pos[:, np.newaxis, :] - pos[np.newaxis, :, :]
        dist = np.sqrt((diff ** 2).sum(axis=2))
        safe_dist = np.maximum(dist, 1e-8)
        rep_factor = k * k / safe_dist ** 2
        np.fill_diagonal(rep_factor, 0.0)
        rep = (diff * rep_factor[:, :, np.newaxis]).sum(axis=1)
        rep = np.nan_to_num(rep, nan=0.0, posinf=0.0, neginf=0.0)
        attr = np.zeros((n, 2))
        for i, j in adj:
            d = pos[i] - pos[j]
            dlen = max(float(np.sqrt((d ** 2).sum())), 1e-8)
            attr[i] -= d * dlen / k
            attr[j] += d * dlen / k
        # Gravity: weak pull toward center keeps nodes from drifting to edges
        grav = (center - pos) * gravity
        disp = rep + attr + grav
        disp_norm = np.sqrt((disp ** 2).sum(axis=1, keepdims=True))
        disp_norm = np.maximum(disp_norm, 1e-8)
        pos += disp / disp_norm * np.minimum(disp_norm, temp)
        pos = np.nan_to_num(pos, nan=0.5)
        pos = np.clip(pos, 0.05, 0.95)

    return {nid: (float(pos[idx[nid], 0]), float(pos[idx[nid], 1]))
            for nid in node_ids}


def _circular_layout(graph_data):
    """Each chain occupies an arc; contacts appear as chords.

    With 2 chains the arcs sit at top and bottom (180° each).
    With N chains the circle is divided into N equal arcs with small gaps.
    Residues within each arc are sorted by residue number.
    """
    import math
    nodes   = graph_data["nodes"]
    chains  = graph_data["chains"]
    n_ch    = len(chains)

    chain_nodes = {c: sorted(
        [nd for nd in nodes if nd["chain"] == c],
        key=lambda nd: nd["resnum"],
    ) for c in chains}

    pos      = {}
    gap_rad  = math.radians(12)          # gap between arcs
    total_gap = gap_rad * n_ch
    arc_each  = (2 * math.pi - total_gap) / max(n_ch, 1)
    radius    = 0.40

    for i, chain in enumerate(chains):
        group = chain_nodes.get(chain, [])
        n = len(group)
        if n == 0:
            continue
        # Arc centre angle: rotate so first chain starts at top
        arc_start = -math.pi / 2 + i * (arc_each + gap_rad)
        arc_end   = arc_start + arc_each

        for j, node in enumerate(group):
            angle = arc_start + (arc_end - arc_start) * j / max(n - 1, 1)
            x = 0.5 + radius * math.cos(angle)
            y = 0.5 + radius * math.sin(angle)
            pos[node["id"]] = (x, y)

    return pos


def _bfs_cluster_layout(graph_data):
    """BFS from the highest-degree node per chain.

    Residues that are graph-neighbours cluster together; the BFS depth is
    mapped to the x-axis offset within each chain column.
    """
    from collections import deque
    nodes   = graph_data["nodes"]
    chains  = graph_data["chains"]
    n_chains = len(chains)

    adj = {n["id"]: [] for n in nodes}
    for e in graph_data["edges"]:
        adj[e["source"]].append(e["target"])
        adj[e["target"]].append(e["source"])

    chain_nodes = {c: sorted(
        [n for n in nodes if n["chain"] == c],
        key=lambda n: n["resnum"],
    ) for c in chains}

    pos = {}
    for i, chain in enumerate(chains):
        group = [n["id"] for n in chain_nodes.get(chain, [])]
        if not group:
            continue
        node_set = set(group)
        seed = max(group, key=lambda nid: len([nb for nb in adj[nid] if nb in node_set]))

        depth = {seed: 0}
        order = [seed]
        queue = deque([seed])
        while queue:
            cur = queue.popleft()
            for nb in adj[cur]:
                if nb in node_set and nb not in depth:
                    depth[nb] = depth[cur] + 1
                    order.append(nb)
                    queue.append(nb)
        for nid in group:
            if nid not in depth:
                depth[nid] = 9999
                order.append(nid)

        max_d = max(depth[nid] for nid in order if depth[nid] < 9999) or 1
        by_depth = {}
        for nid in order:
            by_depth.setdefault(min(depth[nid], max_d), []).append(nid)

        cx = 0.5 if n_chains == 1 else 0.1 + 0.8 * i / (n_chains - 1)
        for nid in order:
            d = min(depth[nid], max_d)
            peers = by_depth[d]
            pi = peers.index(nid)
            pos[nid] = (
                cx + (d / max_d - 0.5) * 0.28,
                0.08 + 0.84 * pi / max(len(peers) - 1, 1),
            )
    return pos


def _kamada_kawai_layout(graph_data):
    """Stress-minimisation layout (Kamada-Kawai).

    Visual distance between nodes is proportional to their shortest-path
    distance in the contact graph, so tightly connected clusters end up
    spatially close regardless of chain identity.
    """
    import math
    import numpy as np
    from collections import deque

    nodes    = graph_data["nodes"]
    node_ids = [n["id"] for n in nodes]
    n        = len(node_ids)
    if n == 0:
        return {}
    if n == 1:
        return {node_ids[0]: (0.5, 0.5)}

    idx = {nid: i for i, nid in enumerate(node_ids)}

    adj = {nid: [] for nid in node_ids}
    for e in graph_data["edges"]:
        adj[e["source"]].append(e["target"])
        adj[e["target"]].append(e["source"])

    def bfs(start):
        d = {start: 0}
        q = deque([start])
        while q:
            cur = q.popleft()
            for nb in adj[cur]:
                if nb not in d:
                    d[nb] = d[cur] + 1
                    q.append(nb)
        return d

    # Graph distance matrix; fill with sentinel first
    D = np.full((n, n), float(n * 10))
    for nid in node_ids:
        for other, d in bfs(nid).items():
            D[idx[nid], idx[other]] = d
    np.fill_diagonal(D, 0.0)

    # Cap disconnected pairs at diameter+1 so they don't become outliers
    finite_mask = D < n * 10
    diam = float(D[finite_mask].max()) if finite_mask.any() else 1.0
    D[~finite_mask] = diam + 1.0

    L = D / max(diam, 1.0)            # target length (normalised to [0, ~1])
    K = 1.0 / np.maximum(D ** 2, 1e-8)
    np.fill_diagonal(K, 0.0)

    # Random start
    rng = np.random.default_rng(0)
    pos = rng.uniform(0.1, 0.9, (n, 2))

    # Iterative KK: one Newton step per most-stressed node, up to n*8 rounds
    for _ in range(n * 8):
        delta = np.zeros(n)
        for m in range(n):
            dEx = dEy = 0.0
            for j in range(n):
                if j == m:
                    continue
                dx = pos[m, 0] - pos[j, 0]
                dy = pos[m, 1] - pos[j, 1]
                dist = max(math.sqrt(dx*dx + dy*dy), 1e-8)
                f = K[m, j] * (1 - L[m, j] / dist)
                dEx += f * dx
                dEy += f * dy
            delta[m] = math.sqrt(dEx*dEx + dEy*dEy)

        m = int(np.argmax(delta))
        if delta[m] < 1e-4:
            break

        for _ in range(50):
            dEx = dEy = 0.0
            d2x = d2y = dxy = 0.0
            for j in range(n):
                if j == m:
                    continue
                dx = pos[m, 0] - pos[j, 0]
                dy = pos[m, 1] - pos[j, 1]
                dist  = max(math.sqrt(dx*dx + dy*dy), 1e-8)
                dist3 = dist ** 3
                k, l  = K[m, j], L[m, j]
                dEx += k * (dx - l * dx / dist)
                dEy += k * (dy - l * dy / dist)
                d2x += k * (1 - l * dy*dy / dist3)
                d2y += k * (1 - l * dx*dx / dist3)
                dxy += k * l * dx * dy / dist3
            if math.sqrt(dEx*dEx + dEy*dEy) < 1e-4:
                break
            det = d2x * d2y - dxy * dxy
            if abs(det) < 1e-10:
                break
            pos[m, 0] -= (d2y * dEx - dxy * dEy) / det
            pos[m, 1] -= (d2x * dEy - dxy * dEx) / det

    # Percentile-based normalisation: outliers don't squish the main cluster
    lo = np.percentile(pos, 5,  axis=0)
    hi = np.percentile(pos, 95, axis=0)
    rng2 = np.maximum(hi - lo, 1e-8)
    pos = np.clip(0.07 + 0.86 * (pos - lo) / rng2, 0.05, 0.95)

    return {nid: (float(pos[idx[nid], 0]), float(pos[idx[nid], 1]))
            for nid in node_ids}


# ---------------------------------------------------------------------------
# Helpers for Qt drawing
# ---------------------------------------------------------------------------

# Matplotlib linestyles and markers (Agg rendering — no Qt backend needed)
def _grouped_layout(graph_data):
    """Position nodes grouped by chain, sorted by residue number within each chain.

    2 chains  → bipartite left/right columns.
    3+ chains → evenly-spaced columns across the canvas.

    Returns {node_id: (x, y)} in [0.05, 0.95]².
    """
    nodes    = graph_data["nodes"]
    chains   = graph_data["chains"]
    n_chains = len(chains)

    chain_nodes = {c: sorted(
        [n for n in nodes if n["chain"] == c],
        key=lambda n: n["resnum"],
    ) for c in chains}

    pos = {}
    for i, chain in enumerate(chains):
        group = chain_nodes.get(chain, [])
        n = len(group)
        if n == 0:
            continue
        cx = 0.5 if n_chains == 1 else 0.1 + 0.8 * i / (n_chains - 1)
        for j, node in enumerate(group):
            y = 0.92 - 0.84 * j / max(n - 1, 1)
            pos[node["id"]] = (cx, y)
    return pos


_EDGE_STYLES = {
    "sc-sc": dict(linestyle="solid",  linewidth=1.2, color="#888888"),
    "bb-bb": dict(linestyle="dotted", linewidth=1.2, color="#888888"),
    "bb-sc": dict(linestyle="dashed", linewidth=1.2, color="#888888"),
}
_CHAIN_MARKERS = ["o", "s", "^", "D", "*", "P"]


# ---------------------------------------------------------------------------
# Custom widget that draws the graph pixmap via paintEvent
# (bypasses all QLabel display quirks)
# ---------------------------------------------------------------------------

class _GraphWidget(object):
    """QWidget that scales the graph pixmap to fill the widget, tracking the
    draw transform so hit-testing in _label_hit stays accurate."""

    def __new__(cls, panel, pixmap):
        from pymol.Qt import QtWidgets, QtGui, QtCore

        class _W(QtWidgets.QWidget):
            def __init__(self, p, pm):
                super().__init__()
                self._panel = p
                self._pm = pm
                self._draw_scale = 1.0
                self._draw_offset = (0, 0)
                self._zoom = 1.0
                self._pan  = (0, 0)
                self._drag_anchor = None   # (start_x - pan_x, start_y - pan_y)
                self.setMouseTracking(True)

            # -- pixmap update -------------------------------------------
            def setPixmap(self, pm):
                self._pm = pm
                self.update()

            # -- base geometry (fit-to-window at zoom=1) -----------------
            def _base(self):
                if not (self._pm and not self._pm.isNull()):
                    return 1.0, (0, 0)
                pw, ph = self._pm.width(), self._pm.height()
                ww, wh = self.width(), self.height()
                if ww == 0 or wh == 0 or pw == 0 or ph == 0:
                    return 1.0, (0, 0)
                s = min(ww / pw, wh / ph)
                return s, ((ww - int(pw * s)) // 2, (wh - int(ph * s)) // 2)

            # -- paint ---------------------------------------------------
            def paintEvent(self, event):
                if not (self._pm and not self._pm.isNull()):
                    return
                pw, ph = self._pm.width(), self._pm.height()
                base_s, (base_ox, base_oy) = self._base()
                total_s = base_s * self._zoom
                sw = int(pw * total_s)
                sh = int(ph * total_s)
                ox = base_ox + self._pan[0]
                oy = base_oy + self._pan[1]
                self._draw_scale  = total_s
                self._draw_offset = (ox, oy)
                scaled = self._pm.scaled(
                    sw, sh,
                    QtCore.Qt.KeepAspectRatio,
                    QtCore.Qt.SmoothTransformation,
                )
                painter = QtGui.QPainter(self)
                painter.drawPixmap(ox, oy, scaled)
                painter.end()

            # -- scroll-wheel zoom ---------------------------------------
            def wheelEvent(self, ev):
                factor = 1.15 if ev.angleDelta().y() > 0 else 1 / 1.15
                old_zoom = self._zoom
                self._zoom = max(0.3, min(8.0, self._zoom * factor))
                actual = self._zoom / old_zoom
                # Keep point under cursor fixed
                mx, my = ev.x(), ev.y()
                _, (base_ox, base_oy) = self._base()
                px, py = self._pan
                self._pan = (
                    int(mx - base_ox - (mx - base_ox - px) * actual),
                    int(my - base_oy - (my - base_oy - py) * actual),
                )
                self.update()

            # -- drag to pan (right-button or middle-button) -------------
            def mousePressEvent(self, ev):
                lb = QtCore.Qt.LeftButton
                rb = QtCore.Qt.RightButton
                mb = QtCore.Qt.MiddleButton
                if ev.button() in (rb, mb):
                    self._drag_anchor = (ev.x() - self._pan[0],
                                        ev.y() - self._pan[1])
                elif ev.button() == lb:
                    # Try node hit first; if miss, start pan
                    nid = self._panel._label_hit(ev.x(), ev.y())
                    if nid:
                        self._panel._on_node_click(nid)
                    else:
                        self._drag_anchor = (ev.x() - self._pan[0],
                                             ev.y() - self._pan[1])

            def mouseMoveEvent(self, ev):
                if self._drag_anchor is not None:
                    ax_, ay_ = self._drag_anchor
                    self._pan = (ev.x() - ax_, ev.y() - ay_)
                    self.update()
                else:
                    nid = self._panel._label_hit(ev.x(), ev.y())
                    self.setToolTip(
                        self._panel._node_tooltip(nid) if nid else "")

            def mouseReleaseEvent(self, ev):
                self._drag_anchor = None

            # -- double-click resets zoom/pan ----------------------------
            def mouseDoubleClickEvent(self, ev):
                self._zoom = 1.0
                self._pan  = (0, 0)
                self.update()

        return _W(panel, pixmap)


# ---------------------------------------------------------------------------
# Main panel
# ---------------------------------------------------------------------------

_active_viewers = []


def _show_contact_panel(graph_data, obj_name, chains):
    panel = _PPIContactPanel(graph_data, obj_name, chains)
    panel.show()
    _active_viewers.append(panel)


# ---------------------------------------------------------------------------
# [BACKUP] Matplotlib-based panel — kept in case QPainter version needs revert
# To revert: swap _PPIContactPanel / _PPIContactPanelMpl names in _show_contact_panel
# ---------------------------------------------------------------------------

class _PPIContactPanelMpl:
    """Contact map panel: matplotlib graph (as image) + sortable contacts table."""

    # Figure geometry (pixels at 100 dpi)
    _FIG_W, _FIG_H = 10, 8      # inches
    _DPI           = 100
    _AX_RECT       = [0.02, 0.05, 0.74, 0.92]   # [left, bottom, width, height]
    _HIT_RADIUS    = 0.035       # data-unit click/hover radius

    def __init__(self, graph_data, obj_name, chains):
        self._graph    = graph_data
        self._obj      = obj_name
        self._chains   = chains
        self._pos      = {}        # {node_id: (x, y)} in [0,1]×[0,1]
        self._selected = None
        self._pixmap   = None
        self._ax_bbox  = None      # axes bounding box in figure pixels

        self._compute_layout()
        self._render()
        self._build_window()
        self._populate_table()

    # ------------------------------------------------------------------
    def _compute_layout(self):
        node_ids   = [n["id"] for n in self._graph["nodes"]]
        edge_pairs = [(e["source"], e["target"]) for e in self._graph["edges"]]
        self._pos  = _spring_layout(node_ids, edge_pairs)

    # ------------------------------------------------------------------
    def _render(self):
        """Draw graph with matplotlib Agg → QPixmap. Called once + on selection change."""
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.lines import Line2D
        import matplotlib.patches as mpatches
        from pymol.Qt import QtGui

        fig = Figure(figsize=(self._FIG_W, self._FIG_H),
                     dpi=self._DPI, facecolor="white")
        ax     = fig.add_axes(self._AX_RECT)
        leg_ax = fig.add_axes([0.78, 0.05, 0.21, 0.92])

        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_facecolor("white")

        pos = self._pos

        # Edges
        # H-bond edges: draw as a directed red arrow (replaces the plain line).
        # Non-H-bond edges: plain grey line with contact-class linestyle.
        for e in self._graph["edges"]:
            src, tgt = e["source"], e["target"]
            if src not in pos or tgt not in pos:
                continue
            hdir  = e.get("hbond_dir", "")
            style = _EDGE_STYLES.get(e["contact_class"], _EDGE_STYLES["sc-sc"])
            if hdir:
                did = src if hdir == "A_to_B" else tgt
                aid = tgt if hdir == "A_to_B" else src
                ax.annotate(
                    "", xy=pos[aid], xytext=pos[did],
                    arrowprops=dict(
                        arrowstyle="-|>", color="#cc0000",
                        lw=2.0, linestyle=style["linestyle"],
                        shrinkA=12, shrinkB=12,
                    ),
                    zorder=2,
                )
            else:
                x1, y1 = pos[src]; x2, y2 = pos[tgt]
                ax.plot([x1, x2], [y1, y2], zorder=1, **style)

        # Nodes (one scatter per chain for distinct markers)
        chain_marker = {c: _CHAIN_MARKERS[i % len(_CHAIN_MARKERS)]
                        for i, c in enumerate(self._chains)}
        for chain in self._chains:
            ns = [n for n in self._graph["nodes"]
                  if n["chain"] == chain and n["id"] in pos]
            if not ns:
                continue
            xs = [pos[n["id"]][0] for n in ns]
            ys = [pos[n["id"]][1] for n in ns]
            cs = [_CLASS_COLOR.get(n["cls"], _CLASS_COLOR["other"]) for n in ns]
            ax.scatter(xs, ys, c=cs,
                       marker=chain_marker.get(chain, "o"),
                       s=600, edgecolors="white", linewidths=1.5, zorder=3)

        # Residue labels (aa+resnum, white text centered on each node)
        for n in self._graph["nodes"]:
            if n["id"] not in pos:
                continue
            x, y = pos[n["id"]]
            label = f"{n['aa']}{n['resnum']}"
            ax.text(x, y, label, ha="center", va="center",
                    fontsize=7.5, fontweight="bold", color="white", zorder=5)

        # Selection ring
        if self._selected and self._selected in pos:
            x, y = pos[self._selected]
            ax.plot(x, y, "o", ms=20, mfc="none",
                    mec="black", mew=2.5, zorder=4)

        # Legend
        leg_ax.axis("off")
        items = []
        for cls, lbl in [("pos","Positive (K/R/H)"), ("neg","Negative (D/E)"),
                          ("polar","Polar"), ("hydrophobic","Hydrophobic"),
                          ("aromatic","Aromatic (F/Y/W)"), ("other","Other")]:
            items.append(mpatches.Patch(facecolor=_CLASS_COLOR[cls],
                                        edgecolor="white", label=lbl))
        items.append(mpatches.Patch(color="none", label=""))
        for ctype, lbl in [("sc-sc","sc–sc"),("bb-bb","bb–bb"),("bb-sc","bb–sc")]:
            st = _EDGE_STYLES[ctype]
            items.append(Line2D([0],[0], color=st["color"],
                                 linestyle=st["linestyle"], lw=1.5, label=lbl))
        # H-bond = same linestyle but red; show all three variants
        for ctype, lbl in [("sc-sc","H-bond sc–sc"),
                            ("bb-bb","H-bond bb–bb"),
                            ("bb-sc","H-bond bb–sc")]:
            items.append(Line2D([0],[0], color="#cc0000",
                                 linestyle=_EDGE_STYLES[ctype]["linestyle"],
                                 lw=2.0, label=lbl))
        items.append(mpatches.Patch(color="none", label=""))
        for i, ch in enumerate(self._chains):
            mk = _CHAIN_MARKERS[i % len(_CHAIN_MARKERS)]
            items.append(Line2D([0],[0], marker=mk, color="w",
                                 markerfacecolor="#666", ms=8, label=f"Chain {ch}"))
        leg_ax.legend(handles=items, loc="upper left", fontsize=8,
                      frameon=True, framealpha=0.9,
                      borderpad=0.5, labelspacing=0.35)

        # Render via Agg → PNG bytes → QPixmap
        import io
        canvas = FigureCanvasAgg(fig)
        canvas.draw()

        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=self._DPI, bbox_inches=None)
        buf.seek(0)
        png_bytes = buf.read()

        self._pixmap = QtGui.QPixmap()
        self._pixmap.loadFromData(bytes(png_bytes))

        # Cache axes pixel bbox for coordinate mapping
        self._ax_bbox  = ax.get_window_extent()
        self._fig_px_w = int(self._FIG_W * self._DPI)
        self._fig_px_h = int(self._FIG_H * self._DPI)

    # ------------------------------------------------------------------
    def _build_window(self):
        from pymol.Qt import QtWidgets, QtCore

        self._win = QtWidgets.QDialog()
        self._win.setWindowTitle("PPI Contact Map")
        self._win.resize(980, 780)

        root = QtWidgets.QVBoxLayout(self._win)
        root.setContentsMargins(4, 4, 4, 4)
        root.setSpacing(4)

        tabs = QtWidgets.QTabWidget()
        root.addWidget(tabs, stretch=1)

        # Graph tab — widget scales to fill available space as window resizes
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        self._glabel = _GraphWidget(self, self._pixmap)
        scroll.setWidget(self._glabel)
        tabs.addTab(scroll, "Graph")

        # Contacts table tab
        self._table = QtWidgets.QTableWidget()
        self._table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self._table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self._table.setSortingEnabled(True)
        self._table.cellClicked.connect(self._on_table_click)
        tabs.addTab(self._table, "Contacts")

        self._status = QtWidgets.QLabel(
            "Click node → select in PyMOL  |  Scroll to zoom  |  Drag to pan  |  Double-click to reset")
        self._status.setStyleSheet(
            "font-size: 10px; color: #555; padding: 2px 4px;")
        root.addWidget(self._status)

    # ------------------------------------------------------------------
    def _populate_table(self):
        from pymol.Qt import QtWidgets, QtCore

        cols = ["Node 1", "Node 2", "Type", "H-bond"]
        self._table.setColumnCount(len(cols))
        self._table.setHorizontalHeaderLabels(cols)
        edges = self._graph["edges"]
        self._table.setRowCount(len(edges))
        for row, e in enumerate(edges):
            for col, val in enumerate([
                e["source"], e["target"], e["contact_class"],
                "✓" if e.get("hbond_dir") else "",
            ]):
                item = QtWidgets.QTableWidgetItem(str(val))
                item.setFlags(item.flags() & ~QtCore.Qt.ItemIsEditable)
                self._table.setItem(row, col, item)
        self._table.resizeColumnsToContents()
        self._table.horizontalHeader().setStretchLastSection(True)

    # ------------------------------------------------------------------
    def _label_hit(self, wx, wy):
        """Map widget pixel coords → nearest node_id, or None."""
        if self._ax_bbox is None or self._pixmap is None:
            return None
        # Invert the scale+offset applied in paintEvent
        scale = getattr(self._glabel, "_draw_scale", 1.0)
        ox, oy = getattr(self._glabel, "_draw_offset", (0, 0))
        if scale == 0:
            return None
        # Pixmap pixel coords (origin top-left)
        fpx = (wx - ox) / scale
        fpy = (wy - oy) / scale
        # Flip Y: matplotlib origin is bottom-left
        fy = self._fig_px_h - fpy
        fx = fpx
        bb = self._ax_bbox
        if not (bb.x0 <= fx <= bb.x1 and bb.y0 <= fy <= bb.y1):
            return None
        # Data coords [0,1]×[0,1]
        dx = (fx - bb.x0) / bb.width
        dy = (fy - bb.y0) / bb.height
        best_id, best_d = None, self._HIT_RADIUS ** 2
        for nid, (nx, ny) in self._pos.items():
            d = (dx - nx) ** 2 + (dy - ny) ** 2
            if d < best_d:
                best_d, best_id = d, nid
        return best_id

    # ------------------------------------------------------------------
    def _on_node_click(self, node_id):
        from pymol import cmd
        self._selected = node_id
        self._render()
        self._glabel.setPixmap(self._pixmap)
        try:
            chain, rest = node_id.split(":", 1)
            resnum = rest[1:]
            cmd.select("ppi_sel", f"{self._obj} and chain {chain} and resi {resnum}")
            cmd.zoom("ppi_sel", buffer=5)
        except Exception:
            pass
        self._status.setText(f"Selected: {node_id}")

    def _on_table_click(self, row, col):
        from pymol import cmd
        n1 = self._table.item(row, 0)
        n2 = self._table.item(row, 1)
        if not (n1 and n2):
            return
        node1_id = n1.text()
        node2_id = n2.text()
        # Highlight first node in graph
        self._selected = node1_id
        self._render()
        self._glabel.setPixmap(self._pixmap)
        # Select both residues in PyMOL
        sels = []
        for node_id in [node1_id, node2_id]:
            try:
                chain, rest = node_id.split(":", 1)
                resnum = rest[1:]
                sels.append(f"({self._obj} and chain {chain} and resi {resnum})")
            except Exception:
                pass
        if sels:
            cmd.select("ppi_sel", " or ".join(sels))
            cmd.zoom("ppi_sel", buffer=5)
        self._status.setText(f"Selected: {node1_id} ↔ {node2_id}")

    def _node_tooltip(self, node_id):
        nd = next((n for n in self._graph["nodes"] if n["id"] == node_id), {})
        nc = sum(1 for e in self._graph["edges"]
                 if e["source"] == node_id or e["target"] == node_id)
        nh = sum(1 for e in self._graph["edges"]
                 if (e["source"] == node_id or e["target"] == node_id)
                 and e.get("hbond_dir"))
        return (f"{node_id}  |  {nd.get('cls','')}  "
                f"|  {nc} contacts, {nh} H-bonds")

    # ------------------------------------------------------------------
    def show(self):
        self._win.show()
        self._win.raise_()
        self._win.activateWindow()


# ---------------------------------------------------------------------------
# QPainter-based interactive panel (draggable nodes, zoom/pan)
# ---------------------------------------------------------------------------

def _draw_node_shape(painter, shape, cx, cy, r):
    """Draw a filled shape centred at (cx, cy) with radius r using current brush/pen."""
    import math
    from pymol.Qt import QtCore, QtGui
    cx, cy, r = float(cx), float(cy), float(r)
    if shape == "circle":
        painter.drawEllipse(QtCore.QPointF(cx, cy), r, r)
    elif shape == "square":
        painter.drawRect(QtCore.QRectF(cx - r, cy - r, 2*r, 2*r))
    elif shape == "triangle":
        pts = QtGui.QPolygonF([
            QtCore.QPointF(cx,            cy - r),
            QtCore.QPointF(cx + r*0.866,  cy + r*0.5),
            QtCore.QPointF(cx - r*0.866,  cy + r*0.5),
        ])
        painter.drawPolygon(pts)
    elif shape == "diamond":
        pts = QtGui.QPolygonF([
            QtCore.QPointF(cx,     cy - r),
            QtCore.QPointF(cx + r, cy),
            QtCore.QPointF(cx,     cy + r),
            QtCore.QPointF(cx - r, cy),
        ])
        painter.drawPolygon(pts)
    elif shape == "star":
        pts = []
        for i in range(10):
            a = math.pi/2 + i * math.pi/5
            ri = r if i % 2 == 0 else r * 0.45
            pts.append(QtCore.QPointF(cx + ri*math.cos(a), cy - ri*math.sin(a)))
        painter.drawPolygon(QtGui.QPolygonF(pts))
    else:   # cross / fallback
        t = r * 0.35
        pts = QtGui.QPolygonF([
            QtCore.QPointF(cx-t, cy-r), QtCore.QPointF(cx+t, cy-r),
            QtCore.QPointF(cx+t, cy-t), QtCore.QPointF(cx+r, cy-t),
            QtCore.QPointF(cx+r, cy+t), QtCore.QPointF(cx+t, cy+t),
            QtCore.QPointF(cx+t, cy+r), QtCore.QPointF(cx-t, cy+r),
            QtCore.QPointF(cx-t, cy+t), QtCore.QPointF(cx-r, cy+t),
            QtCore.QPointF(cx-r, cy-t), QtCore.QPointF(cx-t, cy-t),
        ])
        painter.drawPolygon(pts)


class _PPIGraphWidget:
    """Interactive QPainter graph widget — nodes draggable, scroll-zoom, drag-pan."""

    _ML        = 45    # left margin
    _MR        = 190   # right margin — reserved for legend (keeps nodes clear)
    _MT        = 45    # top margin
    _MB        = 45    # bottom margin
    _NODE_R    = 18    # node radius at zoom=1
    _ARROW_LEN = 10    # arrowhead size at zoom=1

    def __new__(cls, panel):
        import math
        from pymol.Qt import QtWidgets, QtGui, QtCore

        class _W(QtWidgets.QWidget):
            def __init__(self, p):
                super().__init__()
                self._panel = p
                self._zoom  = 1.0
                self._pan   = (0, 0)
                self._drag_node   = None
                self._pan_anchor  = None
                self._click_start = None   # detect click vs drag on empty space
                self.setMouseTracking(True)
                self.setMinimumSize(400, 300)

            # ---- coordinate helpers -----------------------------------
            def _graph_area(self):
                """Return (x0, y0, aw, ah) of the graph drawing area in widget pixels."""
                g = _PPIGraphWidget
                w, h = self.width(), self.height()
                return g._ML, g._MT, w - g._ML - g._MR, h - g._MT - g._MB

            def _to_px(self, dx, dy):
                x0, y0, aw, ah = self._graph_area()
                cx = x0 + aw / 2.0
                cy = y0 + ah / 2.0
                bx = x0 + dx * aw
                by = y0 + (1 - dy) * ah
                return (cx + (bx - cx) * self._zoom + self._pan[0],
                        cy + (by - cy) * self._zoom + self._pan[1])

            def _from_px(self, sx, sy):
                x0, y0, aw, ah = self._graph_area()
                cx = x0 + aw / 2.0
                cy = y0 + ah / 2.0
                bx = (sx - self._pan[0] - cx) / self._zoom + cx
                by = (sy - self._pan[1] - cy) / self._zoom + cy
                return ((bx - x0) / max(aw, 1),
                        1 - (by - y0) / max(ah, 1))

            def _node_r(self):
                return max(10, int(_PPIGraphWidget._NODE_R * self._zoom))

            def _hit_node(self, sx, sy):
                r = self._node_r()
                best_id, best_d = None, (r * 1.3) ** 2
                for nid, (dx, dy) in self._panel._pos.items():
                    px, py = self._to_px(dx, dy)
                    d = (sx - px)**2 + (sy - py)**2
                    if d < best_d:
                        best_d, best_id = d, nid
                return best_id

            # ---- painting ---------------------------------------------
            def paintEvent(self, event):
                painter = QtGui.QPainter(self)
                painter.setRenderHint(QtGui.QPainter.Antialiasing)
                painter.fillRect(self.rect(), QtGui.QColor("white"))

                graph = self._panel._graph
                pos   = self._panel._pos
                sel   = self._panel._selected
                r     = self._node_r()
                ls_map = {
                    "solid":  QtCore.Qt.SolidLine,
                    "dotted": QtCore.Qt.DotLine,
                    "dashed": QtCore.Qt.DashLine,
                }

                # -- edges ---------------------------------------------
                for e in graph["edges"]:
                    src, tgt = e["source"], e["target"]
                    if src not in pos or tgt not in pos:
                        continue
                    ctype = e.get("contact_class", "sc-sc")
                    style = _EDGE_STYLES.get(ctype, _EDGE_STYLES["sc-sc"])
                    ls    = ls_map.get(style["linestyle"], QtCore.Qt.SolidLine)
                    hdir  = e.get("hbond_dir", "")

                    if hdir:
                        did = src if hdir == "A_to_B" else tgt
                        aid = tgt if hdir == "A_to_B" else src
                        x1, y1 = self._to_px(*pos[did])
                        x2, y2 = self._to_px(*pos[aid])
                        ddx, ddy = x2 - x1, y2 - y1
                        length = math.sqrt(ddx*ddx + ddy*ddy)
                        if length < 2*r:
                            continue
                        ux, uy = ddx/length, ddy/length
                        # shorten both ends by node radius
                        sx1 = x1 + ux*r;  sy1 = y1 + uy*r
                        sx2 = x2 - ux*r;  sy2 = y2 - uy*r
                        color = QtGui.QColor("#cc0000")
                        pen = QtGui.QPen(color, 2.0, ls)
                        painter.setPen(pen)
                        painter.drawLine(QtCore.QPointF(sx1, sy1),
                                         QtCore.QPointF(sx2, sy2))
                        # arrowhead
                        a = _PPIGraphWidget._ARROW_LEN * max(0.7, self._zoom)
                        px_, py_ = -uy, ux   # perpendicular
                        p1 = QtCore.QPointF(sx2,             sy2)
                        p2 = QtCore.QPointF(sx2-ux*a+px_*a*.5, sy2-uy*a+py_*a*.5)
                        p3 = QtCore.QPointF(sx2-ux*a-px_*a*.5, sy2-uy*a-py_*a*.5)
                        painter.setBrush(QtGui.QBrush(color))
                        painter.setPen(QtCore.Qt.NoPen)
                        painter.drawPolygon(QtGui.QPolygonF([p1, p2, p3]))
                        painter.setBrush(QtCore.Qt.NoBrush)
                    else:
                        x1, y1 = self._to_px(*pos[src])
                        x2, y2 = self._to_px(*pos[tgt])
                        pen = QtGui.QPen(QtGui.QColor(style["color"]),
                                         style["linewidth"], ls)
                        painter.setPen(pen)
                        painter.setBrush(QtCore.Qt.NoBrush)
                        painter.drawLine(QtCore.QPointF(x1, y1),
                                         QtCore.QPointF(x2, y2))

                # -- nodes + labels ------------------------------------
                nodes_by_id = {n["id"]: n for n in graph["nodes"]}
                font = painter.font()
                font.setBold(True)
                font.setPixelSize(max(8, int(r * 0.75)))
                painter.setFont(font)

                for nid, (dx, dy) in pos.items():
                    n  = nodes_by_id.get(nid, {})
                    px_, py_ = self._to_px(dx, dy)
                    c  = QtGui.QColor(n.get("color", _CLASS_COLOR["other"]))
                    painter.setPen(QtGui.QPen(QtGui.QColor("white"), 2))
                    painter.setBrush(QtGui.QBrush(c))
                    _draw_node_shape(painter, n.get("shape","circle"), px_, py_, r)

                    # selection ring
                    if nid == sel:
                        painter.setPen(QtGui.QPen(QtGui.QColor("black"), 2.5))
                        painter.setBrush(QtCore.Qt.NoBrush)
                        painter.drawEllipse(QtCore.QPointF(px_, py_), r+5, r+5)

                    # label
                    label = f"{n.get('aa','')}{n.get('resnum','')}"
                    painter.setPen(QtGui.QPen(QtGui.QColor("white")))
                    painter.setBrush(QtCore.Qt.NoBrush)
                    painter.drawText(
                        QtCore.QRectF(px_-r, py_-r, 2*r, 2*r),
                        QtCore.Qt.AlignCenter, label)

                # -- legend --------------------------------------------
                self._draw_legend(painter)
                painter.end()

            def _draw_legend(self, painter):
                from pymol.Qt import QtCore, QtGui
                # Anchored inside the reserved right margin — guaranteed no overlap
                lx = self.width() - _PPIGraphWidget._MR + 8
                ly = 8
                row_h, pad, icon_w = 17, 7, 24
                lw = _PPIGraphWidget._MR - 16

                chains = self._panel._chains
                ls_map = {
                    "solid":  QtCore.Qt.SolidLine,
                    "dotted": QtCore.Qt.DotLine,
                    "dashed": QtCore.Qt.DashLine,
                }
                # Build item list
                items = []
                for cls, lbl in [("pos","Positive (K/R/H)"),("neg","Negative (D/E)"),
                                  ("polar","Polar"),("hydrophobic","Hydrophobic"),
                                  ("aromatic","Aromatic (F/Y/W)"),("other","Other")]:
                    items.append(("color", _CLASS_COLOR[cls], lbl))
                items.append(None)
                for ctype, lbl in [("sc-sc","sc–sc"),("bb-bb","bb–bb"),("bb-sc","bb–sc")]:
                    items.append(("line", ctype, lbl))
                items.append(("hbond", None, "H-bond"))   # single red arrow entry
                items.append(None)
                for i, ch in enumerate(chains):
                    items.append(("chain", _CHAIN_SHAPES[i % len(_CHAIN_SHAPES)],
                                  f"Chain {ch}"))

                lh = sum(row_h if it else row_h // 2 for it in items) + 2 * pad

                painter.setPen(QtGui.QPen(QtGui.QColor("#aaaaaa"), 1))
                painter.setBrush(QtGui.QBrush(QtGui.QColor(255, 255, 255, 210)))
                painter.drawRect(lx, ly, lw, lh)

                font = painter.font()
                font.setBold(False)
                font.setPixelSize(10)
                painter.setFont(font)

                iy = ly + pad + row_h // 2
                for it in items:
                    if it is None:
                        iy += row_h // 2
                        continue
                    kind, val, lbl = it
                    ix = lx + pad
                    if kind == "color":
                        painter.setBrush(QtGui.QBrush(QtGui.QColor(val)))
                        painter.setPen(QtCore.Qt.NoPen)
                        painter.drawRect(ix, iy - 5, 11, 11)
                    elif kind == "line":
                        st = _EDGE_STYLES.get(val, _EDGE_STYLES["sc-sc"])
                        ls = ls_map.get(st["linestyle"], QtCore.Qt.SolidLine)
                        painter.setPen(QtGui.QPen(QtGui.QColor(st["color"]), 1.5, ls))
                        painter.setBrush(QtCore.Qt.NoBrush)
                        painter.drawLine(ix, iy, ix + icon_w, iy)
                    elif kind == "hbond":
                        # Single solid red line + arrowhead
                        painter.setPen(QtGui.QPen(QtGui.QColor("#cc0000"), 1.8,
                                                  QtCore.Qt.SolidLine))
                        painter.setBrush(QtGui.QBrush(QtGui.QColor("#cc0000")))
                        painter.drawLine(ix, iy, ix + 14, iy)
                        p1 = QtCore.QPointF(ix + icon_w, iy)
                        p2 = QtCore.QPointF(ix + 14, iy - 4)
                        p3 = QtCore.QPointF(ix + 14, iy + 4)
                        painter.setPen(QtCore.Qt.NoPen)
                        painter.drawPolygon(QtGui.QPolygonF([p1, p2, p3]))
                    elif kind == "chain":
                        painter.setBrush(QtGui.QBrush(QtGui.QColor("#666")))
                        painter.setPen(QtGui.QPen(QtGui.QColor("white"), 1))
                        _draw_node_shape(painter, val, ix + 9, iy, 8)

                    painter.setPen(QtGui.QPen(QtGui.QColor("black")))
                    painter.setBrush(QtCore.Qt.NoBrush)
                    painter.drawText(
                        QtCore.QRectF(ix + icon_w + 4, iy - 7, lw - icon_w - 10, 14),
                        QtCore.Qt.AlignVCenter | QtCore.Qt.AlignLeft, lbl)
                    iy += row_h

            # ---- interaction -----------------------------------------
            def wheelEvent(self, ev):
                factor = 1.15 if ev.angleDelta().y() > 0 else 1/1.15
                old_z  = self._zoom
                self._zoom = max(0.2, min(10.0, self._zoom * factor))
                f  = self._zoom / old_z
                mx, my = ev.x(), ev.y()
                px, py = self._pan
                self._pan = (int(mx - (mx - px) * f),
                             int(my - (my - py) * f))
                self.update()

            def mousePressEvent(self, ev):
                lb = QtCore.Qt.LeftButton
                rb = QtCore.Qt.RightButton
                mb = QtCore.Qt.MiddleButton
                if ev.button() == lb:
                    nid = self._hit_node(ev.x(), ev.y())
                    if nid:
                        self._drag_node = nid
                        self._panel._on_node_click(nid)
                    else:
                        self._pan_anchor  = (ev.x() - self._pan[0],
                                             ev.y() - self._pan[1])
                        self._click_start = (ev.x(), ev.y())
                elif ev.button() in (rb, mb):
                    self._pan_anchor = (ev.x() - self._pan[0],
                                        ev.y() - self._pan[1])

            def mouseMoveEvent(self, ev):
                if self._drag_node:
                    dx, dy = self._from_px(ev.x(), ev.y())
                    dx = max(0.02, min(0.98, dx))
                    dy = max(0.02, min(0.98, dy))
                    self._panel._pos[self._drag_node] = (dx, dy)
                    self.update()
                elif self._pan_anchor:
                    ax_, ay_ = self._pan_anchor
                    self._pan = (ev.x() - ax_, ev.y() - ay_)
                    self.update()
                else:
                    nid = self._hit_node(ev.x(), ev.y())
                    self.setToolTip(
                        self._panel._node_tooltip(nid) if nid else "")

            def mouseReleaseEvent(self, ev):
                # Short left-click on empty space → deselect
                if (ev.button() == QtCore.Qt.LeftButton
                        and self._click_start and not self._drag_node):
                    sx, sy = self._click_start
                    if abs(ev.x()-sx) < 6 and abs(ev.y()-sy) < 6:
                        if self._panel._selected:
                            self._panel._deselect()
                self._drag_node   = None
                self._pan_anchor  = None
                self._click_start = None

            def mouseDoubleClickEvent(self, ev):
                self._zoom = 1.0
                self._pan  = (0, 0)
                self.update()

        return _W(panel)


class _PPIContactPanel:
    """Qt-native contact panel — QPainter graph with draggable nodes."""

    def __init__(self, graph_data, obj_name, chains):
        self._graph    = graph_data
        self._obj      = obj_name
        self._chains   = chains
        self._pos      = {}
        self._selected = None

        self._compute_layout()
        self._build_window()
        self._populate_table()

    _LAYOUTS = [
        "Kamada-Kawai (stress)",
        "Spring (force-directed)",
        "BFS cluster",
        "Circular (by chain)",
        "Grouped (columns)",
    ]

    def _compute_layout(self, name=None):
        if name is None:
            name = self._LAYOUTS[0]
        if name == "Spring (force-directed)":
            node_ids   = [n["id"] for n in self._graph["nodes"]]
            edge_pairs = [(e["source"], e["target"]) for e in self._graph["edges"]]
            self._pos  = _spring_layout(node_ids, edge_pairs)
        elif name == "Kamada-Kawai (stress)":
            self._pos = _kamada_kawai_layout(self._graph)
        elif name == "BFS cluster":
            self._pos = _bfs_cluster_layout(self._graph)
        elif name == "Grouped (columns)":
            self._pos = _grouped_layout(self._graph)
        else:
            self._pos = _circular_layout(self._graph)

    def _build_window(self):
        from pymol.Qt import QtWidgets, QtCore

        self._win = QtWidgets.QDialog()
        self._win.setWindowTitle("PPI Contact Map")
        self._win.resize(1200, 780)

        root = QtWidgets.QVBoxLayout(self._win)
        root.setContentsMargins(4, 4, 4, 4)
        root.setSpacing(4)

        # --- Layout toolbar ---
        toolbar = QtWidgets.QHBoxLayout()
        toolbar.setContentsMargins(2, 2, 2, 0)
        toolbar.addWidget(QtWidgets.QLabel("Layout:"))
        self._layout_combo = QtWidgets.QComboBox()
        self._layout_combo.addItems(self._LAYOUTS)
        self._layout_combo.setFixedWidth(180)
        self._layout_combo.currentTextChanged.connect(self._on_layout_change)
        toolbar.addWidget(self._layout_combo)
        reset_btn = QtWidgets.QPushButton("\u21ba Reset")
        reset_btn.setFixedWidth(72)
        reset_btn.setToolTip("Recompute layout from scratch")
        reset_btn.clicked.connect(self._on_layout_reset)
        toolbar.addWidget(reset_btn)
        toolbar.addStretch()
        root.addLayout(toolbar)

        splitter = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        root.addWidget(splitter, stretch=1)

        self._gwidget = _PPIGraphWidget(self)
        splitter.addWidget(self._gwidget)

        self._table = QtWidgets.QTableWidget()
        self._table.setEditTriggers(
            QtWidgets.QAbstractItemView.NoEditTriggers)
        self._table.setSelectionBehavior(
            QtWidgets.QAbstractItemView.SelectRows)
        self._table.setSortingEnabled(True)
        self._table.cellClicked.connect(self._on_table_click)
        splitter.addWidget(self._table)

        splitter.setSizes([820, 340])

        self._status = QtWidgets.QLabel(
            "Drag node to move  |  Scroll to zoom  |  "
            "Right-drag to pan  |  Dbl-click to reset view")
        self._status.setStyleSheet(
            "font-size: 10px; color: #555; padding: 2px 4px;")
        root.addWidget(self._status)

    def _populate_table(self):
        from pymol.Qt import QtWidgets, QtCore
        cols = ["Node 1", "Node 2", "Type", "H-bond"]
        self._table.setColumnCount(len(cols))
        self._table.setHorizontalHeaderLabels(cols)
        edges = self._graph["edges"]
        self._table.setRowCount(len(edges))
        for row, e in enumerate(edges):
            for col, val in enumerate([
                e["source"], e["target"], e["contact_class"],
                "✓" if e.get("hbond_dir") else "",
            ]):
                item = QtWidgets.QTableWidgetItem(str(val))
                item.setFlags(item.flags() & ~QtCore.Qt.ItemIsEditable)
                self._table.setItem(row, col, item)
        self._table.resizeColumnsToContents()
        self._table.horizontalHeader().setStretchLastSection(True)

    def _on_layout_change(self, name):
        self._compute_layout(name)
        self._gwidget.update()

    def _on_layout_reset(self):
        self._compute_layout(self._layout_combo.currentText())
        self._gwidget.update()

    def _on_node_click(self, node_id):
        from pymol import cmd
        # Toggle: clicking the already-selected node deselects
        if node_id == self._selected:
            self._deselect()
            return
        # Hide sticks from previous selection
        if self._selected:
            try:
                cmd.hide("sticks", "ppi_sel")
            except Exception:
                pass
        self._selected = node_id
        self._gwidget.update()
        # Collect the node + all contact partners
        partners = [e["target"] for e in self._graph["edges"]
                    if e["source"] == node_id]
        partners += [e["source"] for e in self._graph["edges"]
                     if e["target"] == node_id]
        all_nodes = [node_id] + partners
        parts = []
        for nid in all_nodes:
            try:
                chain, rest = nid.split(":", 1)
                parts.append(f"(chain {chain} and resi {rest[1:]})")
            except Exception:
                pass
        if parts:
            cmd.select("ppi_sel",
                       f"({self._obj}) and ({' or '.join(parts)})")
            cmd.show("sticks", "ppi_sel")
            cmd.zoom("ppi_sel", buffer=5)
        self._status.setText(
            f"Selected: {node_id}  ({len(partners)} contact partners)")

    def _deselect(self):
        from pymol import cmd
        if self._selected:
            try:
                cmd.hide("sticks", "ppi_sel")
                cmd.delete("ppi_sel")
            except Exception:
                pass
        self._selected = None
        self._gwidget.update()
        self._status.setText(
            "Drag node to move  |  Scroll to zoom  |  "
            "Right-drag to pan  |  Dbl-click to reset view")

    def _on_table_click(self, row, col):
        from pymol import cmd
        n1 = self._table.item(row, 0)
        n2 = self._table.item(row, 1)
        if not (n1 and n2):
            return
        node1_id, node2_id = n1.text(), n2.text()
        self._selected = node1_id
        self._gwidget.update()
        sels = []
        for nid in [node1_id, node2_id]:
            try:
                chain, rest = nid.split(":", 1)
                sels.append(f"({self._obj} and chain {chain} and resi {rest[1:]})")
            except Exception:
                pass
        if sels:
            cmd.select("ppi_sel", " or ".join(sels))
            cmd.zoom("ppi_sel", buffer=5)
        self._status.setText(f"Selected: {node1_id} ↔ {node2_id}")

    def _node_tooltip(self, node_id):
        nd = next((n for n in self._graph["nodes"] if n["id"] == node_id), {})
        nc = sum(1 for e in self._graph["edges"]
                 if e["source"] == node_id or e["target"] == node_id)
        nh = sum(1 for e in self._graph["edges"]
                 if (e["source"] == node_id or e["target"] == node_id)
                 and e.get("hbond_dir"))
        return (f"{node_id}  |  {nd.get('cls','')}  "
                f"|  {nc} contacts, {nh} H-bonds")

    def show(self):
        self._win.show()
        self._win.raise_()
        self._win.activateWindow()
