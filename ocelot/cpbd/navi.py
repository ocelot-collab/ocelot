"""Schedule tracking steps and physics processes along a magnetic lattice."""

from __future__ import annotations

import logging
from collections.abc import Iterable, Iterator
from copy import deepcopy
from typing import TypeAlias

import numpy as np
from numpy.typing import NDArray

from ocelot.cpbd.elements.aperture import Aperture
from ocelot.cpbd.elements.optic_element import OpticElement
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.observation import Observation, ResolvedObservation, position_key
from ocelot.cpbd.physics_proc import EllipticalAperture, PhysProc, RectAperture
from ocelot.cpbd.transformations.transformation import Transformation

_logger_navi = logging.getLogger(__name__ + ".navi")

_Boundary: TypeAlias = OpticElement | Observation
_Step: TypeAlias = tuple[list[Transformation], float, list[PhysProc], NDArray[np.float64]]


def _start_s(proc: PhysProc) -> float:
    """Return a registered process's start in metres, rejecting unbound processes."""
    if proc.s_start is None:
        raise ValueError("A process must be registered before reading its start position.")
    return proc.s_start


def _stop_s(proc: PhysProc) -> float:
    """Return a registered process's stop in metres, rejecting unbound processes."""
    if proc.s_stop is None:
        raise ValueError("A process must be registered before reading its stop position.")
    return proc.s_stop


class ProcessTable:
    """Keep process registrations and the ordered subset of pending point kicks."""

    def __init__(self, lattice: MagneticLattice) -> None:
        """Create an empty process table for the given lattice."""
        self.proc_list: list[PhysProc] = []
        self.kick_proc_list: list[PhysProc] = []
        self.lat = lattice

    def _boundary(self, elem: _Boundary, arg_name: str) -> tuple[ResolvedObservation, float]:
        """Return the resolved (index, face) and its distance from the entrance in metres.

        A plain element denotes its entrance. Keep the resolved face alongside
        the distance so thin elements at the same coordinate remain distinct.
        Include ``arg_name`` in errors for missing or ambiguous locations.
        """

        try:
            index, face = self.lat.resolve_observation(elem, "entrance")
        except ValueError as exc:
            raise ValueError(f"{arg_name}: {exc}") from exc
        stop = index + (face == "exit")
        s = float(np.sum([e.l for e in self.lat.sequence[:stop]]))
        if face == "centre":
            s += self.lat.sequence[index].l / 2
        return (index, face), s

    def searching_kick_proc(self, physics_proc: PhysProc, elem1: OpticElement) -> None:
        """Register a zero-distance process for one application at its start.

        Explicit observations use their longitudinal coordinates. For plain
        elements preserve the original rule for an identical pair or a
        zero-length ``elem1`` followed immediately by the stop element.
        Registration order breaks ties between kicks at the same position.
        """

        if physics_proc._observations:
            is_kick = physics_proc.s_start == physics_proc.s_stop
        else:
            assert physics_proc.indx0 is not None
            is_kick = (physics_proc.indx0 == physics_proc.indx1 or
                       (physics_proc.indx0 + 1 == physics_proc.indx1 and elem1.l == 0))
            if is_kick:
                physics_proc.indx1 = physics_proc.indx0
                physics_proc.s_stop = physics_proc.s_start
        if is_kick:
            self.kick_proc_list.append(physics_proc)
            self.kick_proc_list.sort(key=_start_s)

    def add_physics_proc(self, physics_proc: PhysProc, elem1: _Boundary, elem2: _Boundary) -> None:
        """Bind ``physics_proc`` to two lattice positions, prepare it and register it.

        Store the actual elements, their absolute sequence indices and the
        start and stop coordinates in metres. Explicit observations also
        retain their faces for tracking and process-specific preparation.
        """
        if any(proc is physics_proc for proc in self.proc_list):
            raise ValueError(
                f"add_physics_proc: instance {physics_proc!r} is already in proc_list. "
                "Each physics process instance can be added only once."
            )
        start, s0 = self._boundary(elem1, "add_physics_proc: invalid start element")
        stop, s1 = self._boundary(elem2, "add_physics_proc: invalid stop element")
        explicit = isinstance(elem1, Observation) or isinstance(elem2, Observation)
        if explicit and position_key(stop) < position_key(start):
            raise ValueError("add_physics_proc: stop precedes start in the lattice")

        # Index observations survive copies and reset_position(). The original
        # element objects remain available through start_elem and end_elem.
        physics_proc._observations = (Observation(*start), Observation(*stop)) if explicit else None
        physics_proc.indx0, physics_proc.indx1 = start[0], stop[0]
        physics_proc.start_elem = self.lat.sequence[start[0]]
        physics_proc.end_elem = self.lat.sequence[stop[0]]
        physics_proc.s_start, physics_proc.s_stop = s0, s1

        self.searching_kick_proc(physics_proc, physics_proc.start_elem)
        physics_proc.counter = physics_proc.step
        physics_proc.prepare(self.lat)

        _logger_navi.debug("Registering %s from %s to %s", type(physics_proc).__name__, start, stop)
        self.proc_list.append(physics_proc)


class Navigator:
    """Schedule tracking maps and physics processes in lattice order.

    ``unit_step`` sets the base distance in metres. A process with ``step=2``
    normally runs every two base steps. A process boundary can shorten a step.
    For either boundary a plain element selects its entrance. An observation
    selects an exact face of one placement, even at a shared coordinate.

    Examples
    --------
    >>> import ocelot as ocl
    >>> d = ocl.Drift(l=1.)
    >>> nav = ocl.Navigator(ocl.MagneticLattice([d, d]), unit_step=0.1)
    >>> point = d.centre(occurrence=1)
    >>> nav.add_physics_proc(ocl.CopyBeam(), point, point)
    """

    def __init__(self, lattice: MagneticLattice, unit_step: float = 1.0) -> None:
        """Start at the entrance of ``lattice`` with a base step in metres."""

        self.lat = lattice
        if len(self.lat.sequence) < 2:
            _logger_navi.warning("The lattice contains only one element. Adding a physics process might not work.")
        self.process_table = ProcessTable(self.lat)
        self.ref_process_table = deepcopy(self.process_table)

        self.z0 = 0.  # current position of navigator
        self.n_elem = 0  # current index of the element in lattice
        self._at_observation = False
        self.sum_lengths = 0.  # sum_lengths = Sum[lat.sequence[i].l, {i, 0, n_elem-1}]
        self.unit_step = unit_step  # global minimum unit step in [m] for all physics processes
        self.proc_kick_elems = []
        self.kill_process = False  # for case when calculations are needed to terminated e.g. from gui
        self.inactive_processes = [] # processes are sometimes deactivated during tracking

    def get_current_element(self):
        if self.n_elem < len(self.lat.sequence):
            return self.lat.sequence[self.n_elem]

    def reset_position(self) -> None:
        """Return to the lattice entrance and restore the registered processes.

        The restored processes are copies, including those already applied at
        point observations. Each copy is rebound to its original placement and
        prepared again. Retrieve the new instances with ``nav.get_phys_procs()``
        after calling ``nav.reset_position()``.
        """
        _logger_navi.debug(" reset position")
        self.z0 = 0.  # current position of navigator
        self.n_elem = 0  # current index of the element in lattice
        self._at_observation = False
        self.sum_lengths = 0.  # sum_lengths = Sum[lat.sequence[i].l, {i, 0, n_elem-1}]
        self.process_table = deepcopy(self.ref_process_table)
        self.process_table.lat = self.lat
        self.inactive_processes = []
        self._update_references()
        for physics_proc in self.process_table.proc_list:
            physics_proc.prepare(self.lat)


    def go_to_start(self):
        self.reset_position()

    def get_phys_procs(self):
        """
        method return list of all physics processes which were added

        :return: list, list of PhysProc(s)
        """
        return self.process_table.proc_list

    def add_physics_proc(self, physics_proc: PhysProc, elem1: _Boundary, elem2: _Boundary) -> None:
        """Schedule a process from ``elem1`` to ``elem2`` and save it for resets.

        Plain elements denote their entrances. Use ``q.entrance, q.exit`` to
        cover all of a quadrupole. At equal longitudinal coordinates an
        explicit range registers one kick at its start. The face determines
        which thin maps at that coordinate have already acted on the beam.

        :param physics_proc: A fresh instance, e.g. ``SpaceCharge()`` or ``CopyBeam()``.
        :param elem1: Start element or observation.
        :param elem2: Stop element or observation.
        :raises ValueError: For ambiguous or absent positions, a reversed
            observation range or a process already in this navigator.

        Examples
        --------
        Save a snapshot halfway through the second occurrence of ``q``.

        .. code-block:: python

            sample = ocl.CopyBeam()
            point = q.centre(occurrence=1)
            nav.add_physics_proc(sample, point, point)
        """
        _logger_navi.debug(" add_physics_proc: phys proc: " + physics_proc.__class__.__name__)
        self.process_table.add_physics_proc(physics_proc, elem1, elem2)
        self.ref_process_table = deepcopy(self.process_table)

    def add_physics_processes(
        self,
        processes: Iterable[PhysProc],
        elem1s: Iterable[_Boundary],
        elem2s: Iterable[_Boundary],
    ) -> None:
        """Register corresponding processes, starts and stops in one batch.

        Supply equal-length iterables. Each triple follows the rules of
        ``add_physics_proc``. The navigator saves the reset state once.

        Examples
        --------
        Record both sides of a thin lens.

        .. code-block:: python

            points = [lens.entrance, lens.exit]
            nav.add_physics_processes([ocl.CopyBeam(), ocl.CopyBeam()], points, points)
        """
        for process, e1, e2 in zip(processes, elem1s, elem2s):
            self.process_table.add_physics_proc(process, e1, e2)
        self.ref_process_table = deepcopy(self.process_table)

    def activate_apertures(self, start: _Boundary | None = None, stop: _Boundary | None = None) -> None:
        """Register rectangular and elliptical aperture cuts in lattice order.

        With no arguments, select the whole lattice. A plain element denotes
        its entrance. Pass ``ap.exit`` as the stop to include that aperture.
        A reused object requires an explicit occurrence, for example
        ``ap.entrance(occurrence=1)`` to ``ap.exit(occurrence=1)`` for its
        second placement. Distinct objects may share an ID.

        :param start: Inclusive element entrance or observation. Defaults to the lattice entrance.
        :param stop: Exclusive element entrance or observation. Defaults to the lattice end.
        :raises ValueError: For missing or ambiguous positions or a reversed
            explicit range. The navigator registers no new cuts in these cases.

        Examples
        --------
        Select only the second placement of ``ap``.

        .. code-block:: python

            nav.activate_apertures(ap.entrance(occurrence=1), ap.exit(occurrence=1))
        """
        left = self.lat.resolve_observation(start, "entrance") if start is not None else (0, "entrance")
        right = (self.lat.resolve_observation(stop, "entrance") if stop is not None
                 else (len(self.lat.sequence), "entrance"))
        explicit_indices = {point[0] for ref, point in ((start, left), (stop, right))
                            if isinstance(ref, Observation)}
        if explicit_indices and position_key(right) < position_key(left):
            raise ValueError("activate_apertures: stop precedes start in the lattice")
        first = left[0] + (left[1] != "entrance")
        last = right[0] + (right[1] != "entrance")
        apertures: list[_Boundary] = []
        processes: list[PhysProc] = []
        for index in range(first, last):
            elem = self.lat.sequence[index]
            if elem.__class__ is not Aperture:
                continue
            if elem.type == "rect":
                process = RectAperture(xmin=-elem.xmax + elem.dx, xmax=elem.xmax + elem.dx,
                                       ymin=-elem.ymax + elem.dy, ymax=elem.ymax + elem.dy)
            elif elem.type == "ellipt":
                process = EllipticalAperture(xmax=elem.xmax, ymax=elem.ymax, dx=elem.dx, dy=elem.dy)
            else:
                continue
            # Validate every kick location before modifying the process table.
            if index not in explicit_indices:
                self.lat.resolve_element_index(elem)
            apertures.append(Observation(index, "entrance") if explicit_indices else elem)
            processes.append(process)

        if apertures:
            self.add_physics_processes(processes, apertures, apertures)

    def check_overjump(
        self,
        dz: float,
        processes: list[PhysProc],
        phys_steps: NDArray[np.float64],
    ) -> tuple[float, list[PhysProc], NDArray[np.float64]]:
        """Shorten a proposed step to avoid skipping a process boundary.

        ``dz`` is the proposed travel distance in metres. The matching entries
        of ``processes`` and ``phys_steps`` give each due process and the distance
        it integrates in metres. Return the corrected triple, appending point
        kicks to ``processes`` with zero integration distance.
        """
        previous_distances = phys_steps - dz
        if processes:
            stop = min(map(_stop_s, processes))
            if self.z0 + dz > stop:
                dz = stop - self.z0

        # A centre can fall inside an otherwise empty element traversal.
        for proc in self.process_table.proc_list:
            if proc in processes:
                continue
            if proc._observations:
                # Snap to the same boundaries as get_map even when repeated
                # additions of unit_step fall just short of an observation.
                for s in (_start_s(proc), _stop_s(proc)):
                    if self.z0 + 1e-12 < s < self.z0 + dz + 1e-12:
                        dz = s - self.z0
            elif processes and self.z0 < _start_s(proc) < self.z0 + dz:
                dz = _start_s(proc) - self.z0

        # Kicks are sorted by position. All kicks at the nearest reachable
        # coordinate are due together, ordered by face in _map_steps().
        at_entrance = self.z0 == 0 and self.n_elem == 0
        due_kicks = []
        for kick in self.process_table.kick_proc_list:
            kick_s = _start_s(kick)
            if kick_s <= self.z0 and not (at_entrance and kick_s == 0):
                continue
            tolerance = 1e-10 if kick._observations else 0.
            if kick_s <= self.z0 + dz + tolerance:
                dz = min(dz, kick_s - self.z0)
                due_kicks.append(kick)
        phys_steps = previous_distances + dz
        if due_kicks:
            processes.extend(due_kicks)
            phys_steps = np.append(phys_steps, np.zeros(len(due_kicks)))
        return dz, processes, phys_steps

    def get_proc_list(self) -> list[PhysProc]:
        """Return distributed processes active at the current position.

        Explicit intervals use the half-open range [start, stop) in metres
        because both boundaries can be inside one element. Plain element
        ranges use sequence indices. Point kicks are scheduled separately.
        """
        _logger_navi.debug(" get_proc_list: all phys proc = " + str([p.__class__.__name__ for p in self.process_table.proc_list]))
        proc_list = []
        for p in self.process_table.proc_list:
            if p._observations:
                if _start_s(p) - 1e-12 <= self.z0 < _stop_s(p) - 1e-12:
                    proc_list.append(p)
            elif p.indx0 is not None and p.indx1 is not None and p.indx0 <= self.n_elem < p.indx1:
                proc_list.append(p)
        return proc_list

    def hard_edge_step(self, dz):
        # self.sum_lengths
        elem1 = self.lat.sequence[self.n_elem]
        L = self.sum_lengths + elem1.l
        if self.z0 + dz > L:
            dz = L - self.z0
        return dz

    def check_proc_bounds(self, dz, proc_list, phys_steps, active_process):
        for p in proc_list:
            if dz + self.z0 >= p.s_stop and p not in active_process:
                active_process.append(p)
                phys_steps = np.append(phys_steps, dz)

        return active_process, phys_steps

    def remove_used_processes(self, processes):
        """
        in case physics processes are applied and do not more needed they are
        removed from table.  They are moved to self.inactive_processes

        :param processes: list of processes are about to apply
        :return: None
        """
        for p in processes:
            if p in self.process_table.kick_proc_list:
                _logger_navi.debug(" Navigator.remove_used_processes: " + p.__class__.__name__)
                self.process_table.kick_proc_list.remove(p)
                self.process_table.proc_list.remove(p)
                self.inactive_processes.append(p)

    def jump_to(self, z: float | Observation) -> None:
        """Resume navigation at a distance in metres or an explicit observation.

        Reset the registered processes and skip those point kicks upstream
        of the target. No beam is transported. The beam supplied to the
        next tracking call must already describe this location.

        :param z: Distance in [0, lattice length) in metres, or a face of
            a specific occurrence. An explicit exit may be at the line end.
        :raises ValueError: If the distance or observation is invalid.

        Examples
        --------
        ``nav.jump_to(lens.exit)`` skips this lens while retaining the next
        thin map, even if it is at the same longitudinal coordinate.
        """
        self.go_to_start()
        if isinstance(z, Observation):
            point, z = self.process_table._boundary(z, "jump_to: invalid observation")
            index, face = point
            self.n_elem = index + (face == "exit")
            self.sum_lengths = z - self.lat.sequence[index].l / 2 if face == "centre" else z
            self._at_observation = True
            skipped = []
            for proc in self.process_table.kick_proc_list:
                assert proc.indx0 is not None
                start = proc._observations[0].face if proc._observations else "entrance"
                if position_key((proc.indx0, start)) < position_key(point):
                    skipped.append(proc)
        else:
            if not z:
                return
            if z < 0.0 or z >= self.lat.totalLen:
                raise ValueError(f"Invalid z value: {z}")
            for i, element in enumerate(self.lat.sequence):
                if self.sum_lengths + element.l > z:
                    self.n_elem = i
                    break
                self.sum_lengths += element.l
            skipped = [p for p in self.process_table.kick_proc_list if _stop_s(p) < z]

        self.z0 = z
        self.remove_used_processes(skipped)
        for process in self.process_table.proc_list:
            process.z0 = z

    def get_next_step(self) -> Iterator[_Step]:
        """Advance the navigator and yield the remaining tracking steps.

        Each step contains ordered maps, distance in metres, processes to
        apply after those maps and their individual integration distances
        in metres. A zero-distance step can carry maps or point processes
        at different faces of consecutive thin elements.

        Examples
        --------
        Inspect the scheduled processes without transporting particles.

        .. code-block:: python

            for maps, dz, processes, lengths in nav.get_next_step():
                print(nav.z0, dz, [type(proc).__name__ for proc in processes])
            nav.reset_position()
        """
        kicks = self.process_table.kick_proc_list
        if self.kill_process:
            return
        if self._at_observation or (self.z0 == 0 and any(p._observations and p.s_start == 0 for p in kicks)):
            self._at_observation = False
            pending = [p for p in kicks if abs(_start_s(p) - self.z0) < 1e-12]
            self.remove_used_processes(pending)
            current = self.get_current_element()
            if pending or (current is not None and current.l == 0):
                yield from self._map_steps(0., pending, np.zeros(len(pending)))

        while np.abs(self.z0 - self.lat.totalLen) > 1e-10:
            if self.kill_process:
                _logger_navi.info("Killing tracking ... ")
                return
            dz, proc_list, phys_steps = self.get_next()
            if self.z0 + dz > self.lat.totalLen:
                dz = self.lat.totalLen - self.z0

            yield from self._map_steps(dz, proc_list, phys_steps)

    def _map_steps(
        self, dz: float, proc_list: list[PhysProc], phys_steps: NDArray[np.float64]
    ) -> Iterator[_Step]:
        """Yield map and process groups for one scheduled distance ``dz`` in metres.

        Group the due processes by the first thin element that must wait
        until after their application. Each group consumes the maps up to
        that index and receives the corresponding entries of ``phys_steps``.
        Only the first group advances the longitudinal coordinate. The last
        group consumes all remaining maps at that coordinate.
        """
        end = len(self.lat.sequence)
        groups: dict[int, list[int]] = {}
        for i, proc in enumerate(proc_list):
            limit = end
            if proc._observations and abs(_stop_s(proc) - self.z0 - dz) < 1e-10:
                start, stop = proc._observations
                point = start if proc.s_start == proc.s_stop else stop
                assert isinstance(point.element, int)
                boundary = point.element + (point.face == "exit")
                if boundary < end and self.lat.sequence[boundary].l == 0:
                    limit = boundary
            groups.setdefault(limit, []).append(i)

        if not groups or min(groups) == end:
            yield self.get_map(dz), dz, proc_list, phys_steps
            return
        groups.setdefault(end, [])
        for limit, indices in sorted(groups.items()):
            maps = self.get_map(dz, stop_before=limit)
            yield maps, dz, [proc_list[i] for i in indices], phys_steps[indices]
            dz = 0.

    def get_next(self):

        proc_list = self.get_proc_list()

        if len(proc_list) > 0:

            counters = np.array([p.counter for p in proc_list])
            step = counters.min()

            inxs = np.where(counters == step)

            processes = [proc_list[i] for i in inxs[0]]

            phys_steps = np.array([p.step for p in processes])*self.unit_step

            for p in proc_list:
                p.counter -= step
                if p.counter == 0:
                    p.counter = p.step

            dz = np.min(phys_steps)
        else:
            processes = proc_list
            n_elems = len(self.lat.sequence)
            if n_elems >= self.n_elem + 1:
                L = np.sum(np.array([elem.l for elem in self.lat.sequence[:self.n_elem + 1]]))
            else:
                L = self.lat.totalLen
            dz = L - self.z0
            phys_steps = np.array([])
        # check if dz overjumps the stop element
        dz, processes, phys_steps = self.check_overjump(dz, processes, phys_steps)
        processes, phys_steps = self.check_proc_bounds(dz, proc_list, phys_steps, processes)

        _logger_navi.debug(" Navigator.get_next: process: " + " ".join([proc.__class__.__name__ for proc in processes]))

        _logger_navi.debug(" Navigator.get_next: navi.z0=" + str(self.z0) + " navi.n_elem=" + str(self.n_elem) + " navi.sum_lengths="
                           + str(self.sum_lengths) + " dz=" + str(dz))

        _logger_navi.debug(" Navigator.get_next: element type=" + self.lat.sequence[self.n_elem].__class__.__name__ + " element name=" +
                           str(self.lat.sequence[self.n_elem].id))

        self.remove_used_processes(processes)

        return dz, processes, phys_steps

    def __str__(self):
        s = "Navigator: added physics processes: \n"
        for physproc in self.ref_process_table.proc_list:
            s += physproc.__class__.__name__ + " start: " + str(physproc.s_start) + "/ stop: " + str(physproc.s_stop) + "\n"
        return s

    def get_map(self, dz: float, *, stop_before: int | None = None) -> list[Transformation]:
        """Advance by ``dz`` metres and return the ordered active tracking maps.

        By default this includes all thin maps at the destination. The
        scheduler uses ``stop_before`` to defer a thin map at that coordinate
        until after a point process. The index is absolute in the lattice.
        This method advances navigator state without applying the maps.

        Examples
        --------
        ``maps = nav.get_map(0.1)`` advances the navigator by 10 cm.
        """
        sequence = self.lat.sequence
        maps: list[Transformation] = []
        index = self.n_elem
        if index >= len(sequence):
            return maps
        destination = self.z0 + dz
        elem = sequence[index]
        exit_s = self.sum_lengths + elem.l
        while destination + 1e-10 > exit_s and (stop_before is None or index < stop_before):
            distance = exit_s - self.z0
            maps.extend(elem.get_section_tms(start_l=self.z0 + elem.l - exit_s, delta_l=distance))
            self.z0 = exit_s
            dz -= distance
            if index >= len(sequence) - 1:
                break
            index += 1
            elem = sequence[index]
            exit_s += elem.l

        if abs(dz) > 1e-10:
            maps.extend(elem.get_section_tms(start_l=self.z0 + elem.l - exit_s, delta_l=dz))

        self.z0 += dz
        self.sum_lengths = exit_s - elem.l
        self.n_elem = index
        return maps

    def _update_references(self) -> None:
        """Rebind copied processes by index so shared elements keep their placements."""
        self.process_table.lat = self.lat
        for process in self.process_table.proc_list:
            indx0 = process.indx0
            indx1 = process.indx1
            assert indx0 is not None and indx1 is not None
            process.start_elem = self.lat.sequence[indx0]
            process.end_elem = self.lat.sequence[indx1]
