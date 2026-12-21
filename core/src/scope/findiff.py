"""Finite differences vibrational analysis.

Coordinates are in Angstrom; Cartesian Hessians are in Hartree/Bohr^2 and
atomic masses in amu.
"""
from scope import constants
import numpy as np


def _displacement_points(natoms: int):
    """Yields the keyword, atom, axis and sign for each central-difference point."""
    for atom in range(natoms):
        for axis in range(3):
            # The Hessian uses each positive point and the negative point immediately after it.
            yield f'_{atom}_{axis}_pos', atom, axis, 1
            yield f'_{atom}_{axis}_neg', atom, axis, -1


def _check_findiff_reference(job, state, step: float, units: str):
    """Checks that the State and step still match the Job's original geometry."""
    previous = getattr(job, '_findiff_reference', None)
    if previous is None: return

    # Pending points and retries must use the same atom order, cell and step as earlier points.
    labels, coord, cell, old_step, old_units = previous
    matches = tuple(state.labels) == labels and np.shape(state.coord) == coord.shape and np.shape(state.cell_vector) == cell.shape
    if matches:
        matches = np.allclose(state.coord, coord, rtol=0, atol=1e-12) and np.allclose(state.cell_vector, cell, rtol=0, atol=1e-12)
    if not matches or (step, units) != (old_step, old_units):
        raise ValueError('FINDIFF: Reference geometry or step changed; use a new Job for a new batch of displacements')


def prepare_findiff_input(comp, overwrite: bool=False, debug: int=0) -> str:
    """Writes or reuses the QE input for a finite-difference Computation.

    Builds the input State for this point only when writing the file. Returns
    the path to the input file, keeping any existing input unless overwrite=True.
    """
    from scope.software.quantum_espresso.qe_input import gen_qe_input

    comp.check_files()
    if comp.input_exists and not overwrite: return comp.inp_path
    gen_qe_input(comp, input_state=get_findiff_input_state(comp), debug=debug)
    return comp.inp_path


def get_findiff_input_state(comp):
    """Returns the State needed to write one finite-difference SCF input.

    Returns the stored State for the reference SCF. For a displaced SCF, uses
    the atom, axis and sign in the Computation's keyword to build a temporary
    State from the Job's reference geometry and cell.
    """
    from scope.classes_state import State

    job = comp._job
    state_name = comp.qc_data.istate if comp.keyword == 'ref' else job.istate
    found, reference = job.source.find_state(state_name)
    if not found or not hasattr(reference,'coord') or not hasattr(reference,'cell_vector'):
        raise ValueError(f'FINDIFF: State {state_name!r} requires coordinates and cell vectors')

    step  = getattr(job.job_data, 'findiff_displacement', 0.01)
    units = getattr(job.job_data, 'findiff_units', 'bohr')
    _check_findiff_reference(job, reference, step, units)
    if comp.keyword == 'ref': return reference

    # For example, _12_1_neg displaces atom 12 along y in the negative direction.
    _, atom, axis, direction = comp.keyword.split('_')
    sign = {'pos': 1, 'neg': -1}[direction]

    # Input writing needs only the geometry and cell. The State stays out of source.states.
    state             = State(comp.source, comp.name)
    state.labels      = list(reference.labels)
    state.natoms      = len(state.labels)
    state.coord       = apply_coord_displacement(reference.coord, int(atom), int(axis), sign*step, units)
    state.cell_vector = reference.cell_vector
    return state


def setup_findiff_computations(job, qc_data, debug: int=0):
    """Creates the reference SCF and the paired displaced SCFs for a fixed cell.

    Displaced attempts get their geometry during input preparation and store
    their SCF results on the Computation. The reference SCF has a separate
    result State so it can also register on a Job with a shared initial and
    final State. Rebuilds later runs from their existing file pairs before
    recovery is evaluated.
    """
    import os
    from copy import deepcopy

    # 1) Checks the calculation type, reference geometry and displacement settings.
    if qc_data.software != 'qe' or qc_data.comp_type != 'scf' or job.source.object_type != 'cell':
        raise ValueError('FINDIFF: Use a periodic source with software=qe and comp_type=scf')
    found, reference = job.source.find_state(job.istate)
    if not found or not hasattr(reference, 'coord') or not hasattr(reference, 'cell_vector'):
        raise ValueError('FINDIFF: Reference State requires coordinates and cell vectors')

    step  = getattr(job.job_data, 'findiff_displacement', 0.01)
    units = getattr(job.job_data, 'findiff_units', 'bohr')
    coord = np.asarray(reference.coord)
    cell  = np.asarray(reference.cell_vector)
    if coord.shape != (len(reference.labels),3) or not coord.size or np.iscomplexobj(coord) or not np.all(np.isfinite(coord)):
        raise ValueError('FINDIFF: Reference coordinates must be finite Cartesian coordinates')
    if cell.shape != (3,3) or np.iscomplexobj(cell) or not np.all(np.isfinite(cell)):
        raise ValueError('FINDIFF: Reference cell must contain three finite lattice vectors')
    if not np.isfinite(step) or step <= 0 or units not in ['bohr','angstrom']:
        raise ValueError('FINDIFF: Displacement must be a positive distance in bohr or angstrom')
    _check_findiff_reference(job, reference, step, units)

    prefix = f'findiff_{job._workflow._branch.name}_{job._workflow.name}_{job.name}'
    points = {keyword: (atom, axis, sign) for keyword, atom, axis, sign in _displacement_points(len(reference.labels))}
    ref_name = prefix+'_ref'
    if job.istate == ref_name or (job.istate.startswith(prefix) and job.istate[len(prefix):] in points):
        raise ValueError(f'FINDIFF: Initial State {job.istate!r} is reserved for an SCF of this Job')

    # 2) Identifies older attempts with a named input State.
    states = {state.name: state for state in job.source.states}
    old_attempts = []
    old_states = {}
    existing = {comp.keyword for comp in job.computations}
    for comp in job.computations:
        if comp.keyword not in points: continue
        old_name = prefix+comp.keyword
        state_names = (comp.qc_data.istate, comp.qc_data.fstate)
        if state_names == (old_name, old_name):
            old_attempts.append(comp)
            if old_name in states: old_states[comp.keyword] = states[old_name]
        elif comp.qc_data.istate is not None and comp.qc_data.fstate is None:
            old_attempts.append(comp)

    # Validate old generated geometries before releasing them or creating new inputs.
    for keyword, state in old_states.items():
        atom, axis, sign = points[keyword]
        expected = apply_coord_displacement(coord, atom, axis, sign*step, units)
        if list(state.labels) != list(reference.labels) or not np.allclose(state.coord, expected, rtol=0, atol=1e-12) or not np.allclose(state.cell_vector, cell, rtol=0, atol=1e-12):
            raise ValueError('FINDIFF: Reference geometry or step changed; use a new Job for a new batch of displacements')
    ref_state = states.get(ref_name)
    if ref_state is not None:
        if list(ref_state.labels) != list(reference.labels) or not np.allclose(ref_state.coord, coord, rtol=0, atol=1e-12) or not np.allclose(ref_state.cell_vector, cell, rtol=0, atol=1e-12):
            raise ValueError('FINDIFF: Reference geometry or step changed; use a new Job for a new batch of displacements')

    os.makedirs(job.path, exist_ok=True)
    system = job._workflow._branch._system
    if getattr(job, '_findiff_reference', None) is None:
        # Copies the original geometry so later edits to the reference State can be detected.
        job._findiff_reference = (tuple(reference.labels), coord.copy(), cell.copy(), step, units)
        system.should_save = True
    if old_attempts:
        # Redirects existing attempts while keeping their run numbers and results.
        for comp in old_attempts:
            comp.qc_data._mod_attr('istate', None)
            comp.qc_data._mod_attr('fstate', None)
        _release_findiff_states(job, old_states.values())
        system.should_save = True

    # 3) Keeps the reference SCF results separate from the optimized State's results.
    if ref_state is None:
        ref_state = job.source.add_state(ref_name)
        ref_state.set_geometry(list(reference.labels), coord.copy())
        ref_state.set_cell(cell.copy(), deepcopy(reference.cell_param))
        system.should_save = True

    # 4) Rebuilds attempts with existing file pairs and creates run 1 for new points.
    keywords = [*points, 'ref']
    on_disk = _findiff_runs_on_disk(job, set(keywords))
    last_runs = {}
    for comp in job.computations:
        if comp.step == 1: last_runs[comp.keyword] = max(comp.run_number,last_runs.get(comp.keyword,0))
    for keyword in keywords:
        runs = [run for run in on_disk.get(keyword,()) if run > last_runs.get(keyword,0)]
        if keyword not in existing and not runs: runs = [1]
        for run in sorted(runs):
            point_qc   = deepcopy(qc_data)
            state_name = ref_name if keyword == 'ref' else None
            point_qc._mod_attr('istate', state_name)
            point_qc._mod_attr('fstate', state_name)
            point_qc._mod_attr('print_forces', True)
            comp = job.add_computation(point_qc, 1, job.path, comp_keyword=keyword, is_update=run > 1, debug=max(debug-1,0))
            comp.run_number = run
            comp.set_name()
            comp.set_paths()
            system.should_save = True

    if debug > 0: print(f'FINDIFF: {len(points)} displacements and reference SCF; one-sided step {step:g} {units}')


def _findiff_runs_on_disk(job, keywords: set) -> dict[str,list[int]]:
    """Finds run numbers with both QE input and output files for known finite-difference points."""
    from pathlib import Path

    prefix = f'{job.source._sys.name}_{job.source.name}_{job.name}_r'
    runs = {}
    for output in Path(job.path).iterdir():
        if output.suffix != '.out' or not output.name.startswith(prefix): continue
        run, _, keyword = output.stem[len(prefix):].partition('_')
        if keyword not in keywords or not run.isascii() or not run.isdecimal() or run.startswith('0'): continue
        if output.is_file() and output.with_suffix('.input').is_file():
            runs.setdefault(keyword,[]).append(int(run))
    return runs


def _release_findiff_states(job, states):
    """Detaches generated States whose SCF results are retained on their Computations."""
    if not states: return
    system = job._workflow._branch._system

    # Checks State names across every Workflow that uses this source.
    used_names = set()
    for branch in system.branches:
        for workflow in branch.workflows:
            if workflow.source is not job.source: continue
            for other in workflow.jobs:
                used_names.update((other.istate, other.fstate))
                for comp in other.computations:
                    used_names.update((getattr(comp.qc_data, 'istate', None), getattr(comp.qc_data, 'fstate', None)))

    # A generated State may have been used by another Job or given independent results.
    removable = set()
    for state in states:
        if state.name in used_names or set(state.results)-{'energy'} or hasattr(state, 'VNMs'): continue
        if any(comp._job is not job for comp in state.computations): continue
        energy = getattr(state.results.get('energy'), 'value', None)
        forces = getattr(state, 'forces', None)
        if energy is not None or forces is not None:
            if not any(getattr(comp, 'energy', None) == energy and np.array_equal(getattr(comp, 'forces', None), forces) for comp in state.computations):
                continue
        removable.add(state)
    if not removable: return
    # Clears both sides of each State–Computation link before removing the States.
    for comp in job.computations:
        comp.states[:] = [state for state in comp.states if state not in removable]
    for state in removable: state.computations.clear()
    job.source.states[:] = [state for state in job.source.states if state not in removable]


def apply_coord_displacement(coord, atom: int, axis: int, displacement: float=0.01, units: str='angstrom'):
    """Returns Angstrom coordinates with one zero-based atom/axis displaced.

    "units" describes the displacement units, not those of the "coord".
    The input is unchanged; the returned array has shape (natoms, 3).
    """
    # Check inputs
    if np.iscomplexobj(coord):
        raise ValueError("APPLY_COORD_DISPLACEMENT: Coordinates must be real")
    mod_coord = np.array(coord, dtype=float, copy=True)
    if mod_coord.ndim != 2 or mod_coord.shape[1] != 3 or len(mod_coord) == 0 or not np.all(np.isfinite(mod_coord)):
        raise ValueError("APPLY_COORD_DISPLACEMENT: Expected finite (natoms, 3) coordinates")
    if not isinstance(atom, (int, np.integer)) or isinstance(atom, (bool, np.bool_)) or not 0 <= atom < len(mod_coord):
        raise ValueError("APPLY_COORD_DISPLACEMENT: Atom index is out of range")
    if not isinstance(axis, (int, np.integer)) or isinstance(axis, (bool, np.bool_)) or axis not in [0,1,2]:
        raise ValueError("APPLY_COORD_DISPLACEMENT: Axis must be 0, 1 or 2")
    if not np.isfinite(displacement):
        raise ValueError("APPLY_COORD_DISPLACEMENT: Displacement must be finite")

    # Apply the displacement in Angstrom, converting from Bohr if requested
    if units == 'bohr':
        displacement *= constants.bohr2angs
    elif units != 'angstrom':
        raise ValueError("APPLY_COORD_DISPLACEMENT: units must be 'bohr' or 'angstrom'")
    mod_coord[atom,axis] += displacement
    return mod_coord


def get_central_difference(f1, f2, displacement: float=0.01, units: str='bohr', force_units: str='hartree/bohr', debug: int=0):
    """Returns -(F_plus - F_minus)/(2*displacement) in Hartree/Bohr^2.

    f1 and f2 are forces at positive and negative displacements, respectively, with matching shapes;
    displacement is the positive one-sided step;
    units is 'bohr' (default) or 'angstrom';
    force_units is 'hartree/bohr' or 'ry/bohr'; select 'ry/bohr' for forces returned by the QE parser.
    The returned array has the force-array shape; inputs are not modified.
    """
    # Check inputs
    if np.iscomplexobj(f1) or np.iscomplexobj(f2):
        raise ValueError("GET_CENTRAL_DIFFERENCE: Forces must be real")
    f1 = np.asarray(f1, dtype=float)
    f2 = np.asarray(f2, dtype=float)
    if f1.shape != f2.shape or f1.size == 0 or not np.all(np.isfinite(f1)) or not np.all(np.isfinite(f2)): raise ValueError("GET_CENTRAL_DIFFERENCE: Forces must have matching finite nonempty shapes")
    if not np.isfinite(displacement) or displacement <= 0:
        raise ValueError("GET_CENTRAL_DIFFERENCE: Displacement must be finite and positive")
    if units == 'angstrom': displacement *= constants.angs2bohr
    elif units != 'bohr':
        raise ValueError("GET_CENTRAL_DIFFERENCE: units must be 'bohr' or 'angstrom'")

    # Convert the force difference to Hartree/Bohr^2, if necessary
    if force_units == 'ry/bohr':
        factor = constants.ry2har
    elif force_units == 'hartree/bohr':
        factor = 1.0
    else:
        raise ValueError("GET_CENTRAL_DIFFERENCE: force_units must be 'hartree/bohr' or 'ry/bohr'")
    if debug > 0:
        print(f"GET_CENTRAL_DIFFERENCE: step={displacement:g} Bohr, forces={force_units}")

    # Returns the central-difference Hessian entries in Hartree/Bohr^2
    return -(f1-f2) * factor / (2*displacement)


def findiff_displacements(coord, displacement: float=0.01, units: str='bohr'):
    """Returns the 6N displaced Angstrom geometries and their coordinate names.

    coord is a finite (natoms, 3) Angstrom array. displacement is a positive
    one-sided step in units ('bohr' or 'angstrom'). Each zero-based atom/axis
    produces a positive then a negative geometry, named _atom_axis_pos/neg.
    """

    # Check inputs
    if np.iscomplexobj(coord):
        raise ValueError("FINDIFF_DISPLACEMENTS: Coordinates must be real")
    coord = np.asarray(coord, dtype=float)
    if coord.ndim != 2 or coord.shape[1] != 3 or len(coord) == 0 or not np.all(np.isfinite(coord)):
        raise ValueError("FINDIFF_DISPLACEMENTS: Expected finite (natoms, 3) coordinates")
    if not np.isfinite(displacement) or displacement <= 0:
        raise ValueError("FINDIFF_DISPLACEMENTS: Displacement must be finite and positive")
    if units not in ['bohr','angstrom']:
        raise ValueError("FINDIFF_DISPLACEMENTS: units must be 'bohr' or 'angstrom'")
    geoms, names = [], []
    for keyword, atom, axis, sign in _displacement_points(len(coord)):
        geoms.append(apply_coord_displacement(coord, atom, axis, sign*displacement, units))
        names.append(keyword)

    # Returns the 6N displaced geometries and their names
    return geoms, names


def mass_weight_hessian(hessian, masses, debug: int=0):
    """Divides Cartesian Hessian entries by sqrt(m_i*m_j), without modifying inputs.

    hessian is a finite real (3N, 3N) array in Hartree/Bohr^2, ordered by atom
    then x/y/z. masses contains N finite positive masses in amu. The result is
    in Hartree/(Bohr^2*amu); it is not an electron-mass atomic-unit matrix.
    """
    # Check inputs
    if np.iscomplexobj(hessian) or np.iscomplexobj(masses):
        raise ValueError("MASS_WEIGHT_HESSIAN: Hessian and masses must be real")
    hessian = np.asarray(hessian, dtype=float)
    masses  = np.asarray(masses, dtype=float)
    if masses.ndim != 1 or len(masses) == 0 or not np.all(np.isfinite(masses)) or np.any(masses <= 0):
        raise ValueError("MASS_WEIGHT_HESSIAN: Masses must be a finite positive vector")
    if hessian.shape != (3*len(masses),3*len(masses)) or not np.all(np.isfinite(hessian)):
        raise ValueError("MASS_WEIGHT_HESSIAN: Expected a finite (3N, 3N) Hessian")

    # Apply the mass weighting by dividing each Hessian entry by sqrt(m_i*m_j)
    mass_components = np.repeat(masses, 3)
    if debug > 0:
        print(f"MASS_WEIGHT_HESSIAN: {len(masses)} atoms, masses in amu")

    # Returns the mass-weighted Hessian in Hartree/(Bohr^2*amu)
    return hessian / np.sqrt(mass_components[:,None]*mass_components[None,:])


def project_out(hessian, proj_rot: bool=False, proj_tra: bool=True, debug: int=0):
    """Projects uniform translations from a Cartesian Hessian before mass weighting.

    Returns P.T @ hessian @ P, where P removes the three rigid translations.
    With proj_tra=False, returns an independent copy. Rotational projection needs
    geometry information and is not implemented; proj_rot=True raises an error.
    hessian must be finite, real, square and ordered as atom-wise x/y/z.
    """
    # Check inputs
    if proj_rot:
        raise NotImplementedError("PROJECT_OUT: Rotational projection is not implemented")
    if np.iscomplexobj(hessian):
        raise ValueError("PROJECT_OUT: Hessian must be real")
    hessian = np.asarray(hessian, dtype=float)
    if hessian.ndim != 2 or hessian.shape[0] == 0 or hessian.shape[0] != hessian.shape[1] or hessian.shape[0] % 3 or not np.all(np.isfinite(hessian)):
        raise ValueError("PROJECT_OUT: Expected a finite (3N, 3N) Hessian")
    if not proj_tra: return hessian.copy()
    # Project out the three Cartesian translations with a simple projector
    natoms       = len(hessian)//3
    translations = np.tile(np.eye(3), (natoms,1))/np.sqrt(natoms)
    projector    = np.eye(3*natoms) - translations@translations.T
    if debug > 0:
        print("PROJECT_OUT: Removing three Cartesian translations")
    # Return the projected Hessian in Hartree/Bohr^2, without modifying the input
    return projector.T @ hessian @ projector


def get_VNM_from_hessian(hessian, labels: list, masses: list, proj_rot: bool=False, proj_tra: bool=True, discard_translations: bool=False, debug: int=0):
    """Returns mass-weighted VNMs from a Cartesian Hessian in Hartree/Bohr^2.

    labels contains elemental symbols in Hessian atom order; masses supplies the
    calculation's masses in amu. Symmetrizes, optionally projects translations in
    Cartesian space, mass-weights and diagonalizes with a symmetric eigensolver.
    Rotational projection is not implemented. Inputs are not modified.
    With discard_translations=True, requires proj_tra=True and diagonalizes only
    the translation-free subspace, returning 3N-3 modes. Otherwise returns 3N.
    Raw relative Hessian antisymmetry above 1% prints a warning, independently
    of debug. This warning does not prevent diagonalization.

    Frequencies are ascending in cm^-1, with negative values for imaginary modes
    and any near-zero roundoff retained. Modes have unit mass-weighted norm and
    is_mass_weighted=True. Reduced masses are in amu and each VNM retains the
    supplied atomic masses. Intensities and spectroscopic force constants are
    not calculated. This function does not collect or register Job results.
    """
    from scope.classes_qc import VNM
    from scope.connectivity import labels2atnums
    from scope.operations.vecs_and_mats import symmetrize

    # 0) Check atom order and the Cartesian Hessian dimensions
    if np.iscomplexobj(hessian):
        raise ValueError("GET_VNM_FROM_HESSIAN: Hessian must be real")
    hessian = np.asarray(hessian, dtype=float)
    masses  = np.asarray(masses)
    natoms  = len(labels)
    if natoms == 0 or hessian.shape != (3*natoms,3*natoms):
        raise ValueError("GET_VNM_FROM_HESSIAN: Labels and Hessian dimensions must agree")
    atnums = labels2atnums(labels)

    if discard_translations and not proj_tra: raise ValueError("GET_VNM_FROM_HESSIAN: Discarding translations requires proj_tra=True")
    norm      = np.linalg.norm(hessian)
    asymmetry = np.linalg.norm(hessian-hessian.T)/norm if norm else 0.0
    if asymmetry > 0.01: print(f"GET_VNM_FROM_HESSIAN: WARNING: Hessian asymmetry {asymmetry:.2%} exceeds 1%")

    # 1) Symmetrize and project before applying the calculation's atomic masses
    sym_hessian  = symmetrize(hessian)
    proj_hessian = project_out(sym_hessian, proj_rot=proj_rot, proj_tra=proj_tra, debug=max(debug-1,0))
    mw_hessian   = mass_weight_hessian(proj_hessian, masses, debug=max(debug-1,0))
    masses       = np.asarray(masses, dtype=float)

    # 2) Diagonalize and convert eigenvalues to signed wavenumbers
    if discard_translations:
        # Mass-weighted translations span the null space of the projected matrix.
        translations = np.tile(np.eye(3),(natoms,1))*np.sqrt(np.repeat(masses,3))[:,None]
        basis        = np.linalg.qr(translations,mode='complete')[0][:,3:]
        eigenval, eigenvec = np.linalg.eigh(basis.T@mw_hessian@basis)
        eigenvec = basis@eigenvec
    else:
        eigenval, eigenvec = np.linalg.eigh(mw_hessian)
    factor_cminv      = 1/(np.sqrt(constants.amu2au)*constants.cm2har)
    frequencies       = np.sign(eigenval)*np.sqrt(np.abs(eigenval))*factor_cminv
    cartesian_modes   = eigenvec/np.sqrt(np.repeat(masses,3))[:,None]
    reduced_masses    = 1/np.sum(cartesian_modes**2, axis=0)

    # 3) Store the mass-weighted eigenvectors without substituting element-table masses
    atomidxs = list(range(1,natoms+1))
    VNMs = []
    for idx, freq in enumerate(frequencies):
        mode = eigenvec[:,idx].reshape(natoms,3)
        vnm = VNM(idx+1, float(freq), red_mass=float(reduced_masses[idx]))
        vnm.set_mode(atomidxs, atnums, mode[:,0], mode[:,1], mode[:,2], is_mass_weighted=True)
        vnm.masses = masses.tolist()
        VNMs.append(vnm)
    if debug > 0:
        print(f"GET_VNM_FROM_HESSIAN: {len(VNMs)} modes; relative Hessian antisymmetry={asymmetry:.3e}")
    return VNMs


def get_VNM_from_findiff(job: object, proj_rot: bool=False, proj_tra: bool=True, debug: int=0):
    """Collects periodic QE forces and returns 3N-3 VNMs when projecting translations.

    Selects the latest (step, run_number) for every _atom_axis_pos/neg keyword,
    independent of list order. Returns None while any point is missing, pending,
    unsuccessful or lacks forces. A converged SCF with complete forces can
    contribute even if QE stops before normal termination. Invalid stencils
    raise ValueError. Inputs must match the reference State's atom order, cell
    and symmetric displacements.
    Uses submitted atomic masses and actual rounded steps, converting QE forces
    from Ry/Bohr. A 'ref' computation, when present, must supply converged energy
    and forces at the undisplaced geometry; Job registration requires it. The
    returned VNMs exclude translations when proj_tra=True. The Job and its States
    are not modified; rotations are unsupported.
    """
    from pathlib import Path
    from scope.read_write import read_lines_file
    from scope.software.quantum_espresso.qe_parse import parse_findiff_input

    # 0) Identify the reference geometry and the latest attempt at each point
    if proj_rot: raise NotImplementedError("GET_VNM_FROM_FINDIFF: Rotational projection is not implemented")
    found, reference = job.source.find_state(job.istate)
    if not found or not hasattr(reference, 'coord'): raise ValueError("GET_VNM_FROM_FINDIFF: Reference State has no geometry")
    if job.source.object_type != 'cell': raise ValueError("GET_VNM_FROM_FINDIFF: Only fixed-cell periodic QE calculations are supported")
    step  = getattr(job.job_data, 'findiff_displacement', 0.01)
    units = getattr(job.job_data, 'findiff_units', 'bohr')
    geoms, names = findiff_displacements(reference.coord, step, units)
    if any(comp.keyword == 'ref' for comp in job.computations):
        geoms.append(np.asarray(reference.coord,dtype=float))
        names.append('ref')
    latest = {}
    for comp in job.computations:
        if comp.keyword not in names: raise ValueError(f"GET_VNM_FROM_FINDIFF: Unexpected displacement keyword {comp.keyword!r}")
        previous = latest.get(comp.keyword)
        if previous is not None and (comp.step,comp.run_number) == (previous.step,previous.run_number): raise ValueError(f"GET_VNM_FROM_FINDIFF: Duplicate attempt for {comp.keyword}")
        if previous is None or (comp.step,comp.run_number) > (previous.step,previous.run_number): latest[comp.keyword] = comp
    if len(latest) != len(names):
        if debug > 0: print(f"GET_VNM_FROM_FINDIFF: {len(latest)}/{len(names)} displacement points available")
        return None

    # 1) Check submitted geometries and retain forces from the current attempts
    natoms = len(reference.labels)
    coords, forces, masses = [], [], None
    for name, expected in zip(names, geoms):
        comp = latest[name]
        if comp.software != 'qe' or comp.type != 'scf': raise ValueError("GET_VNM_FROM_FINDIFF: Displacements must be QE SCF computations")
        valid = comp.isregistered and getattr(comp,'isgood',False) and not comp.has_update
        if not valid or not Path(comp.out_path).is_file() or getattr(comp,'forces',None) is None:
            if debug > 0: print(f"GET_VNM_FROM_FINDIFF: Waiting for converged forces at {name}, run {comp.run_number}")
            return None
        if name == 'ref' and (getattr(comp,'energy',None) is None or not np.isfinite(comp.energy)):
            if debug > 0: print("GET_VNM_FROM_FINDIFF: Waiting for the reference SCF energy")
            return None
        if not Path(comp.inp_path).is_file(): raise ValueError(f"GET_VNM_FROM_FINDIFF: Missing submitted input {comp.inp_path}")
        labels, coord, atomic_masses, cell = parse_findiff_input(read_lines_file(comp.inp_path), natoms, debug=max(debug-1,0))
        coord         = np.asarray(coord, dtype=float)
        atomic_masses = np.asarray(atomic_masses, dtype=float)
        force         = np.asarray(comp.forces, dtype=float)
        if labels != list(reference.labels) or not np.allclose(coord, expected, rtol=0, atol=1e-6): raise ValueError(f"GET_VNM_FROM_FINDIFF: Geometry or atom order mismatch at {name}")
        if not np.all(np.isfinite(cell)) or not np.allclose(cell, reference.cell_vector, rtol=0, atol=1e-6): raise ValueError(f"GET_VNM_FROM_FINDIFF: Cell mismatch at {name}")
        if not np.all(np.isfinite(atomic_masses)) or np.any(atomic_masses <= 0): raise ValueError(f"GET_VNM_FROM_FINDIFF: Invalid atomic masses at {name}")
        if masses is not None and not np.array_equal(masses, atomic_masses): raise ValueError(f"GET_VNM_FROM_FINDIFF: Atomic masses changed at {name}")
        if force.shape != (natoms,3) or not np.all(np.isfinite(force)): raise ValueError(f"GET_VNM_FROM_FINDIFF: Invalid forces at {name}")
        coords.append(coord)
        forces.append(force)
        masses = atomic_masses

    # 2) Assemble columns using actual positive/negative input separations
    hessian = np.empty((3*natoms,3*natoms))
    for component in range(3*natoms):
        plus, minus = 2*component, 2*component+1
        atom, axis  = divmod(component,3)
        delta       = (coords[plus][atom,axis]-coords[minus][atom,axis])/2
        if delta <= 1e-6: raise ValueError("GET_VNM_FROM_FINDIFF: Step is unresolved at input coordinate precision")
        midpoint = (coords[plus]+coords[minus])/2
        if not np.allclose(midpoint, reference.coord, rtol=0, atol=1e-6): raise ValueError("GET_VNM_FROM_FINDIFF: Displacements are not centered on the reference geometry")
        hessian[:,component] = get_central_difference(forces[plus], forces[minus], delta, units='angstrom', force_units='ry/bohr').reshape(-1)
    return get_VNM_from_hessian(hessian, reference.labels, masses, proj_rot=proj_rot, proj_tra=proj_tra, discard_translations=proj_tra, debug=debug)
