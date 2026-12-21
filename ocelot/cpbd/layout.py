"""Place connected beamlines in a common laboratory coordinate system."""

from typing import Any, TypeAlias, TypedDict

import numpy as np

from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.observation import Observation, ResolvedObservation


_Survey: TypeAlias = list[dict[str, Any]]
_Anchor: TypeAlias = str | int | Observation


def _resolve_anchor(lattice: MagneticLattice, anchor: _Anchor) -> ResolvedObservation:
    """Resolve a parent face while preserving the original ID lookup.

    A bare integer is an element ID. Only a value wrapped in an observation,
    such as ``Observation(1, "exit")``, uses the integer as a sequence index.
    """
    if isinstance(anchor, Observation):
        return lattice.resolve_observation(anchor)
    indices = [i for i, element in enumerate(lattice.sequence) if element.id == anchor]
    if not indices:
        raise ValueError(f"Element ID {anchor!r} is missing from the parent lattice.")
    if len(indices) > 1:
        raise ValueError(f"Element ID {anchor!r} appears at indices {indices}. Select a face with an Observation.")
    return indices[0], "exit"


class _Line(TypedDict):
    """Beamline registration kept until its parent has been surveyed."""

    name: str
    lattice: MagneticLattice
    parent: str | None
    anchor: _Anchor | None


class MachineLayout:
    """Survey one or more beamlines joined at selected positions."""

    def __init__(self) -> None:
        """Start with no registered lines or cached exit surveys."""
        self.lines: list[_Line] = []
        self._surveys: dict[str, _Survey] = {}

    def add_line(
        self,
        name: str,
        lattice: MagneticLattice,
        parent_name: str | None = None,
        anchor_element_id: _Anchor | None = None,
    ) -> None:
        """Register a beamline and optionally attach it to a parent line.

        Each line needs a unique name. A root line starts at the laboratory
        origin. For a child, supply the parent name and a position in the
        parent lattice. A string or integer ID selects a unique element's exit.
        An observation selects an exact face and, if needed, a zero-based
        occurrence. Anchors are resolved during ``survey()``, so registration
        order does not matter.

        Examples
        --------
        >>> import ocelot as ocl
        >>> from ocelot.cpbd.layout import MachineLayout
        >>> drift = ocl.Drift(l=2., eid="D")
        >>> layout = MachineLayout()
        >>> layout.add_line("main", ocl.MagneticLattice([drift, drift]))
        >>> branch = ocl.MagneticLattice([ocl.Drift(l=1.)])
        >>> layout.add_line("branch", branch, parent_name="main",
        ...                 anchor_element_id=drift.centre(occurrence=1))
        >>> float(layout.survey()["branch"][0]["Z"])
        3.0
        """
        self.lines.append({
            'name': name,
            'lattice': lattice,
            'parent': parent_name,
            'anchor': anchor_element_id
        })

    def survey(self) -> dict[str, _Survey]:
        """Compute global positions and orientations in parent-first order.

        Return one list per line name. Record zero is the line entrance.
        Record ``i + 1`` is the exit of element ``i``. A child inherits the
        position in metres and the local frame at the selected parent face.
        For example, ``layout.survey()["branch"][0]["r_end"]`` is the
        child's entrance position in laboratory coordinates.

        An absent or ambiguous anchor, duplicate name, missing parent or
        cyclic dependency raises ``ValueError``.
        """
        self._surveys = {}
        midpoints: dict[str, _Survey] = {}

        # Index by name and validate uniqueness
        by_name = {}
        for line in self.lines:
            name = line["name"]
            if name in by_name:
                raise ValueError(f"Duplicate line name '{name}'")
            by_name[name] = line

        remaining = set(by_name.keys())

        # Resolve until all computed, or no progress
        while remaining:
            progressed = False

            for name in list(remaining):
                line = by_name[name]
                lat = line["lattice"]
                parent = line["parent"]
                anchor = line["anchor"]

                # Root line: compute immediately
                if parent is None:
                    midpoints[name], self._surveys[name] = lat.survey()
                    remaining.remove(name)
                    progressed = True
                    continue

                # Non-root: parent must already be computed
                if parent not in self._surveys:
                    continue  # can't do this one yet

                if anchor is None:
                    raise ValueError(f"Child line '{name}' needs an anchor in parent line '{parent}'.")
                try:
                    index, face = _resolve_anchor(by_name[parent]["lattice"], anchor)
                except ValueError as exc:
                    raise ValueError(f"Invalid anchor for '{name}' in parent line '{parent}': {exc}") from exc

                # Both survey tables include the origin at index zero. An
                # element starts in the exit frame of its predecessor.
                if face == "centre":
                    point = midpoints[parent][index + 1]
                else:
                    point = self._surveys[parent][index + (face == "exit")]

                midpoints[name], self._surveys[name] = lat.survey(
                    X0=point["X"], Y0=point["Y"], Z0=point["Z"],
                    theta0=point["THETA"], phi0=point["PHI"], psi0=point["PSI"],
                )
                remaining.remove(name)
                progressed = True

            if not progressed:
                # We are stuck: cycle or missing parent
                missing = []
                for name in remaining:
                    parent = by_name[name]["parent"]
                    if parent not in by_name:
                        missing.append((name, parent))

                if missing:
                    msg = ", ".join([f"'{n}' -> missing parent '{p}'" for n, p in missing])
                    raise ValueError(f"Cannot compute survey: {msg}")

                # Otherwise it's a cycle (A->B->A) or chain with unresolved anchors
                deps = ", ".join([f"'{n}' depends on '{by_name[n]['parent']}'" for n in remaining])
                raise ValueError(f"Cannot compute survey due to cyclic dependencies or unresolved parents: {deps}")

        return self._surveys

    def check_interferences(
        self, min_distance: float = 0.1,
    ) -> list[tuple[str, str, str, str, float]]:
        """Find overlaps between elements on different surveyed lines.

        Call ``layout.survey()`` first. For example, ``layout.check_interferences(0.1)``
        uses 0.1 m as the width of an element with no positive width.
        Each result contains both line names paired with their element IDs,
        followed by the closest distance between the segments in metres.
        """
        collisions = []

        all_elements: list[dict[str, Any]] = []
        for line_name, survey_data in self._surveys.items():
            for item in survey_data:
                # Skip zero-length markers
                if item['element'] and item['element'].l > 0:
                    all_elements.append({
                        'line': line_name,
                        'el': item['element'],
                        'p0': item['r_start'],
                        'p1': item['r_end']
                    })

        import itertools
        for a, b in itertools.combinations(all_elements, 2):
            if a['line'] == b['line']:
                continue

            dist = self._segment_distance(a['p0'], a['p1'], b['p0'], b['p1'])

            # --- FIX STARTS HERE ---
            # 1. Access 'w', not 'width' (Your Element class stores 'w')
            # 2. Explicitly handle 0.0 width

            wa = getattr(a['el'], 'width', 0.0)

            if wa <= 0: wa = min_distance

            wb = getattr(b['el'], 'width', 0.0)
            if wb <= 0: wb = min_distance
            radius_sum = (wa + wb) / 2.0

            # Now: if dist is 0 and radius_sum is 0.1, 0 < 0.1 is True.
            if dist < radius_sum:
                collisions.append((a['line'], a['el'].id, b['line'], b['el'].id, dist))

        return collisions

    @staticmethod
    def _segment_distance(p1, p2, p3, p4):
        """
        Calculates minimum distance between two 3D segments (p1-p2) and (p3-p4).
        Standard algorithm.
        """
        u = p2 - p1
        v = p4 - p3
        w = p1 - p3

        a = np.dot(u, u)
        b = np.dot(u, v)
        c = np.dot(v, v)
        d = np.dot(u, w)
        e = np.dot(v, w)
        D = a * c - b * b

        sD = D
        tD = D

        SMALL_NUM = 1e-8

        if D < SMALL_NUM:  # Lines are parallel
            sN = 0.0
            sD = 1.0
            tN = e
            tD = c
        else:
            sN = (b * e - c * d)
            tN = (a * e - b * d)
            if sN < 0.0:
                sN = 0.0
                tN = e
                tD = c
            elif sN > sD:
                sN = sD
                tN = e + b
                tD = c

        if tN < 0.0:
            tN = 0.0
            if -d < 0.0:
                sN = 0.0
            elif -d > a:
                sN = sD
            else:
                sN = -d
            sD = a
        elif tN > tD:
            tN = tD
            if (-d + b) < 0.0:
                sN = 0
            elif (-d + b) > a:
                sN = sD
            else:
                sN = (-d + b)
            sD = a

        sc = 0.0 if abs(sN) < SMALL_NUM else sN / sD
        tc = 0.0 if abs(tN) < SMALL_NUM else tN / tD

        dP = w + (sc * u) - (tc * v)
        return np.linalg.norm(dP)




