#!/usr/bin/env python3
import os
import numpy as np
from scope.classes_input       import check_qc_data
from scope.classes_state       import find_state
from scope.constants           import bohr2angs
from scope.other               import get_metal_idxs, get_metal_species
from scope.elementdata         import ElementData 
elemdatabase = ElementData()

QE_PP_RELEASES_URL = "https://github.com/QTC-IQAC/Scope/releases/tag/PP_Libraries"

#######################
def gen_qe_input(comp: object, *, input_state: object | None=None, debug: int=0):
    """Writes a Quantum ESPRESSO pw.x input file for an isolated molecule or a periodic cell.

    Uses comp.qc_data to configure the electronic calculation and any ionic or
    cell relaxation. Selects pseudopotentials and determines plane-wave cutoffs
    using the requested pseudopotential library.

    Uses the supplied State or finds the State named in comp.qc_data.istate.
    The State supplies the atomic coordinates in Å.
    Each atom's element and its spin assignment in comp.source define its QE
    species. Periodic cells use the State's lattice vectors. Isolated molecules
    use a cubic box with edge length comp.qc_data.cubeside in Bohr.

    Parameters:
        comp (Computation): Supplies the source, QC settings and destination comp.inp_path.
        input_state (State | None): Supplies the geometry directly. Required when the Computation has no named initial State.
        debug (int): Prints input-generation details at 1 and adds species and spin information at 2 or higher.

    Returns:
        None. Creates or overwrites the file at comp.inp_path.
    """

    ######################
    ### INITIAL CHECKS ###
    ######################
    ## 1-Verify Information in initial state
    istate = input_state
    if istate is None:
        name = getattr(comp.qc_data,'istate',None)
        if name is None: raise ValueError('GEN_QE_INPUT: This Computation requires an explicit input_state')
        exists, istate = find_state(comp.source, name)
        assert exists, f"istate = {name} does not exist"
    assert hasattr(istate,"labels"), f"istate = {istate.name} doesn't have labels"
    assert hasattr(istate,"coord"),  f"istate = {istate.name} doesn't have coordinates"

    ## 2-Cell or Molecule?
    if   comp.source.object_type == "cell":   system_type = "cell"
    elif comp.source.object_type == "specie": system_type = "molecule"
    else: print(f"GEN_QE_input: unrecognised {comp.source.object_type=}")

    ## 3-Determines the PP_Library path
    if not hasattr(comp.qc_data,"pp_library"): f"PP_Library could not be found. Please set it in the 'qc_data' section of the input. Options are: vanderbilt, efficiency and precision"
    import scope ## Trick to retrieve the relative path
    PP_root = os.path.abspath(scope.__file__).replace("__init__.py","software/quantum_espresso/PP_Libraries/")
    if   comp.qc_data.pp_library.lower() == "efficiency":  PP_path = PP_root + "Efficiency/"
    elif comp.qc_data.pp_library.lower() == "precision":   PP_path = PP_root + "Precision/"
    elif comp.qc_data.pp_library.lower() == "vanderbilt":  PP_path = PP_root + "Vanderbilt_USPP/"
    else: raise ValueError(f"GEN_QE_INPUT: could not recognise PP_library: {comp.qc_data.pp_library}")

    if comp.qc_data.pp_library.lower() in ["efficiency", "precision"]:
        if not os.path.isdir(PP_path) or not os.path.isfile(os.path.join(PP_path, "config.json")):
            lib_name = "Efficiency" if comp.qc_data.pp_library.lower() == "efficiency" else "Precision"
            raise FileNotFoundError(
                f"GEN_QE_INPUT: PP library '{lib_name}' could not be found in:\n"
                f"  {PP_path}\n"
                f"The scope-qc package only ships the Vanderbilt_USPP library.\n"
                f"Please download the '{lib_name}' pseudopotential archive from:\n"
                f"  {QE_PP_RELEASES_URL}\n"
                f"and extract the '{lib_name}' folder inside:\n"
                f"  {PP_root}\n"
                f"so that the file\n"
                f"  {os.path.join(PP_path, 'config.json')}\n"
                f"is present."
            )

    ## Checks requisites
    if system_type == "cell":     
        assert hasattr(istate,"cell_vector"),  f"GEN_QE_input: {comp.qc_data.istate=} doesn't have cell vectors"
        assert istate.charge == int(0),        f"GEN_QE_input: {istate.charge=} must be 0. The STATE charge must be 0"

    if debug >= 1 : print("GEN_QE_INPUT: system_type:", system_type)
    if debug >= 1 : print("GEN_QE_INPUT: creating input in path:", comp.inp_path)

    #########################
    ### DETERMINE SPECIES ###
    #########################
    metal_species            = get_metal_species(istate.labels)        ## 
    species                  = get_label_spin_pairs(comp.source)       ## Spin information is taken from the source
    qe_labels                = get_qe_species_labels(species)
    nspecies                 = len(species)

    # Coordinates follow State order; intended spins must describe those same atoms.
    source_labels = [atom.label for atom in comp.source.atoms]
    spins         = list(comp.source.atomic_spins)
    if len(istate.labels) != len(istate.coord) or sorted(istate.labels) != sorted(source_labels):
        raise ValueError("GEN_QE_INPUT: State and source must describe the same atoms")
    if list(istate.labels) != source_labels:
        spins_by_label = {}
        for label, spin in zip(source_labels, spins): spins_by_label.setdefault(label, set()).add(spin)
        if any(len(values) != 1 for values in spins_by_label.values()):
            raise ValueError("GEN_QE_INPUT: Reordered State with mixed site spins requires an explicit atom mapping")
        spins = [next(iter(spins_by_label[label])) for label in istate.labels]

    if system_type == "molecule":
        ## Checks that the molecular box is large enough to contain the molecule
        if not hasattr(comp.qc_data,'cubeside'):
            raise ValueError("GEN_QE_INPUT: An isolated molecule requires cubeside in Bohr in qc_data")
        check_qc_data(comp.qc_data)
        coord = np.asarray(istate.coord, dtype=float)
        if coord.shape != (len(istate.labels),3) or not coord.size or not np.isfinite(coord).all():
            raise ValueError("GEN_QE_INPUT: The molecular State requires three finite Cartesian coordinates per atom")
        side = comp.qc_data.cubeside * bohr2angs
        span = np.ptp(coord, axis=0).max()
        if side <= span:
            raise ValueError(f"GEN_QE_INPUT: cubeside={comp.qc_data.cubeside} Bohr ({side:.3f} Å) must exceed the largest molecular span ({span:.3f} Å) for State {istate.name!r}. Allow additional space for vacuum.")
        if debug > 0: print(f"GEN_QE_INPUT: box edge {side:.3f} Å, largest molecular span {span:.3f} Å, remaining gap {side-span:.3f} Å")

    # Version 7.1 of QE introduced a new HUBBARD card, which is preferred over the old lda_plus_u keyword. 
    # The new card allows for more flexibility and better control over the Hubbard U parameters. 
    # Therefore, we check the version of QE being used and set a flag accordingly.
    use_hubbard_card = False
    if comp.qc_data.is_hubbard:
        try: qe_version = tuple(int(part) for part in str(comp.qc_data.version).split('.'))
        except ValueError: raise ValueError(f"GEN_QE_INPUT: Expected a numeric QE version such as 7.0, 7.3 or 7.3.1, got {comp.qc_data.version!r}") from None
        use_hubbard_card = qe_version >= (7,1)

    if debug > 1:
        print(f"GEN_QE_INPUT: Received {system_type} with this data:")
        print(f"    species:  {species}")
        print(f"    metal_species: {metal_species}")
        print(f"    metal_indices: {get_metal_idxs(istate.labels)}")
        print(f"    ismagnetic:    {istate.ismagnetic}")

    ####################
    ### WRITES INPUT ###
    ####################
    with open(comp.inp_path, 'w+') as inp:
        print(" &control", file=inp)
        print(f"    calculation='{comp.qc_data.comp_type}'", file=inp)
        print(f"    verbosity='{getattr(comp.qc_data,'verbosity','low').lower()}'", file=inp)
        print( "    restart_mode='from_scratch'", file=inp)
        print(f"    pseudo_dir ='{PP_path}'", file=inp)
        print( "    disk_io='low'", file=inp)
        prefix = os.path.splitext(comp.wf_name)[0] if getattr(comp._job.job_data, 'save_wf', False) else comp.name
        print(f"    prefix='{prefix}'", file=inp)

        ## Keep QE scratch files in the working directory chosen by the batch script.
        print("    outdir='./'", file=inp)

        ## Print forces for finite differences computation.
        if hasattr(comp.qc_data,"print_forces"):
            if comp.qc_data.print_forces and comp.qc_data.comp_type == "scf": print(f"    tprnfor = .true.", file=inp)

        ## Keywords for Optimization-related computations 
        if comp.qc_data.comp_type == "opt" or comp.qc_data.comp_type == "relax" or comp.qc_data.comp_type == "vc-relax":
            print(f"    wf_collect = .true.", file=inp)
            print(f"    tprnfor = .true.", file=inp)
            print(f"    nstep = {comp.qc_data.opt_maxstep}", file=inp)
            print(f"    forc_conv_thr = {comp.qc_data.forc_conv}", file=inp)
        print("/", file=inp)

        #/////////////////////
        #// System control ///
        #/////////////////////
        min_cowfc = 25
        min_corho = 250
        ### Determines cutoffs using the info contained in the Pseudopotentials.
        ### Minimum values are also set
        for idx, spec in enumerate(species):
            pp, cutoff_wfc, cutoff_rho = get_pp(spec[0], PP_path)
            if cutoff_wfc > min_cowfc:      min_cowfc = cutoff_wfc      # updates
            if cutoff_rho > min_corho:      min_corho = cutoff_rho      # updates
            #if cutoff_rho < 10*cutoff_wfc:  min_corho = 10*cutoff_wfc   # updates

        if min_corho < 10*min_cowfc: min_corho = 10*min_cowfc   ## Minimum density cutoff based on the pseudopotential wavefunction cutoff
        if comp.qc_data.comp_type == "vc-relax": 
            min_cowfc *= 2; min_corho *= 2  ## In vc-relax it is convenient to minimize pulay stress

        ## Applies requested cutoffs after determining the automatic floors for this calculation.
        ecutwfc = max(min_cowfc, getattr(comp.qc_data,'ecutwfc',None) or min_cowfc)
        ecutrho = max(min_corho, getattr(comp.qc_data,'ecutrho',None) or min_corho)

        print(" &system", file=inp)
        print("    nosym = .true.", file=inp)

        ## For isolated molecules
        if system_type == "molecule": 
            print(f"    ibrav=1, celldm(1)={comp.qc_data.cubeside}", file=inp)

        ## For Crystals
        elif system_type == "cell":     
            print(f"    ibrav=0,", file=inp)

        print(f"    nat={istate.natoms}, ntyp={nspecies}, ecutwfc={ecutwfc}, ecutrho={float(ecutrho)}", file=inp)
        print(f"    nspin=2,", file=inp)
        print(f"    tot_charge={istate.charge}", file=inp)
        print(f"    tot_magnetization={istate.spin}", file=inp)
  
        ## Starting Magnetization
        for idx, spec in enumerate(species):
            if spec[1] != 0: print(f"    starting_magnetization({idx+1})={spec[1]}", file=inp)

        ## Hubbard: Here it is assumed that the Hubbard U term will apply to all metals
        if comp.qc_data.is_hubbard and not use_hubbard_card:
            print("    lda_plus_u=.true.,", file=inp)
            for idx, spec in enumerate(species):
                if spec[0] in metal_species: print(f"    Hubbard_U({idx+1})={comp.qc_data.uterm}", file=inp)

        if comp.qc_data.is_grimme:
            if comp.qc_data.grimme_type == "d2":
                print("    vdw_corr='grimme-d2'", file=inp)
                print("    dftd3_version=2", file=inp)
            elif comp.qc_data.grimme_type == "d3":
                print("    vdw_corr='grimme-d3'", file=inp)
                print("    dftd3_version=3", file=inp)
            elif comp.qc_data.grimme_type == "d3bj":
                print("    vdw_corr='grimme-d3'", file=inp)
                print("    dftd3_version=4", file=inp)
            elif comp.qc_data.grimme_type == "d3m":
                print("    vdw_corr='grimme-d3'", file=inp)
                print("    dftd3_version=5", file=inp)
            elif comp.qc_data.grimme_type == "d3mbj":
                print("    vdw_corr='grimme-d3'", file=inp)
                print("    dftd3_version=6", file=inp)
            
        if system_type == "molecule": print("    assume_isolated='mp'", file=inp)
        print("/", file=inp)
        
        #////////////////////////
        #// Electrons control ///
        #////////////////////////
        print(f" &electrons", file=inp)
        print(f"    diagonalization='{getattr(comp.qc_data,'diagonalization','david').lower()}'", file=inp)
        print(f"    electron_maxstep= {comp.qc_data.elec_maxstep}", file=inp)
        print(f"    conv_thr={comp.qc_data.elec_conv}", file=inp)
        print(f"    mixing_beta={comp.qc_data.mix_beta}", file=inp)
        print(f"    mixing_mode='{comp.qc_data.mix_mode}'", file=inp)
        print(f"    mixing_ndim={comp.qc_data.mix_ndim}", file=inp)
        print(f"    startingpot='atomic'", file=inp)
        print(f"    startingwfc='atomic+random'", file=inp)
        print("/", file=inp)
   
        #///////////////////
        #// Ions control ///
        #///////////////////
        if comp.qc_data.comp_type == "opt" or comp.qc_data.comp_type == "relax" or comp.qc_data.comp_type == "vc-relax":
            print(" &ions", file=inp)
            print(f"    upscale={comp.qc_data.upscale}", file=inp)
            print(f"    ion_dynamics='{comp.qc_data.ion_dynamics}'", file=inp)
            print(f"    bfgs_ndim={comp.qc_data.bfgs_ndim}", file=inp)
            print(f"    trust_radius_ini= {comp.qc_data.trust_rad_ini}", file=inp)
            print(f"    trust_radius_min= {comp.qc_data.trust_rad_min}", file=inp)
            print("/", file=inp)
        
        #///////////////////
        #// Cell control ///
        #///////////////////
        if comp.qc_data.comp_type == "vc-relax":
            print(" &cell", file=inp)
            print(f"    cell_dynamics='{comp.qc_data.cell_dynamics}'", file=inp)
            print(f"    cell_dofree='all'", file=inp)
            print(f"    cell_factor= 1.2D0", file=inp)
            print(f"    press= {comp.qc_data.pressure}", file=inp)
            if comp.qc_data.pressure == 0: print("    press_conv_thr= 0.5D0", file=inp)
            else:                          print("    press_conv_thr= 0.01D0", file=inp)
            print("/", file=inp)

        #//////////////////
        #// Cell Params ///
        #//////////////////
        if system_type == "cell":
            print("CELL_PARAMETERS angstrom", file=inp)
            print(f"{istate.cell_vector[0][0]:14.6f} {istate.cell_vector[0][1]:14.6f} {istate.cell_vector[0][2]:14.6f}", file=inp)
            print(f"{istate.cell_vector[1][0]:14.6f} {istate.cell_vector[1][1]:14.6f} {istate.cell_vector[1][2]:14.6f}", file=inp)
            print(f"{istate.cell_vector[2][0]:14.6f} {istate.cell_vector[2][1]:14.6f} {istate.cell_vector[2][2]:14.6f}", file=inp)
         
        #///////////////////
        #// Atom Species ///
        #///////////////////
        print("ATOMIC_SPECIES", file=inp)
        for spec in species:
            label  = qe_labels[spec]
            weight = elemdatabase.elementweight[spec[0]]
            pp, cutoff_wfc, cutoff_rho = get_pp(spec[0], PP_path)
            print(f"{label} {weight:6.4f} {pp}", file=inp)
        
        #/////////////////////////////////////////////////////////////////////
        #// Atom Coords, taken from istate, but spins taken from the source //
        #/////////////////////////////////////////////////////////////////////
        print("ATOMIC_POSITIONS angstrom", file=inp)
        for element, coord, spin in zip(istate.labels, istate.coord, spins):
            label = qe_labels[element,spin]
            print(f"{label:4}        {coord[0]:12.6f}   {coord[1]:12.6f}   {coord[2]:12.6f}", file=inp)
        print("K_POINTS gamma", file=inp)

        #//////////////////////////////////////////
        #// HUBBARD data for versions above 7.0 ///
        #//////////////////////////////////////////
        if use_hubbard_card and metal_species:
            print("HUBBARD (atomic)", file=inp)
            for element, spin in species:
                if element not in metal_species: continue
                # The valence d and f shells lie one and two shells below the period.
                block = elemdatabase.elementblock[element]
                shell = elemdatabase.elementperiod[element] - (1 if block == 'd' else 2)
                print(f"U {qe_labels[element,spin]}-{shell}{block} {comp.qc_data.uterm}", file=inp)

#############################
## Submission Files (.sub) ##
#############################
def gen_qe_subfile(comp: object, queue: object, module: str, procs: int=1, exe: str="pw.x", version: float=7.0, launcher: str=None, debug: int=0):
    """Writes the scheduler script for one prepared QE Computation.

    Runs in isolated scratch and returns the output and any requested checkpoint
    to the computation directory. Reuses an available checkpoint for Job
    continuations or for any run with workflow storage. Keeps scratch if
    returning results fails.
    """
    import shlex
    wf_prepare, wf_store = gen_qe_wf_blocks(comp, debug=debug)
    stderr_path = os.path.abspath(os.path.join(comp.path, comp.name+'.stderr'))
    stdout_path = os.path.abspath(os.path.join(comp.path, comp.name+'.stdout'))
    launch_command = _qe_launch_command(queue._environment.scheduler, launcher, exe, procs)

    if debug > 0: print(f"GEN_QE_SUBFILE: Creating submission file for {comp.name}")
    if debug > 0: print(f"GEN_QE_SUBFILE: Using QE Module From Environment: '{module}'")
    if debug > 0: print(f"GEN_QE_SUBFILE: Requesting Cores={procs}")

    with open(comp.sub_path, 'w+') as sub:
        warning_signal = _write_qe_submission_header(sub, queue, comp.name, stdout_path, stderr_path, procs, debug=debug)
        _write_qe_run(sub, queue, module, launch_command, shlex.quote(comp.inp_name), shlex.quote(comp.out_name), wf_prepare, wf_store, warning_signal)
    os.chmod(comp.sub_path, 0o777)


def gen_qe_array_subfile(computations: list, sub_path: str, job_name: str, queue: object, module: str, procs: int=1, exe: str='pw.x', launcher: str=None, *, reference_wf: str | None=None, debug: int=0) -> range:
    """Writes one Slurm or SGE array script for prepared QE Computations from the same Job.

    Each element uses its own prepared input, output and scratch directory.
    When reference_wf is provided, an array containing the reference SCF
    saves to that path. An array of displaced SCFs uses it to initialize
    each SCF in scratch. Reference and displaced SCFs use separate arrays.
    Their prepared inputs must use the checkpoint prefix.

    Returns:
        range: Task indices in Computation order, starting at zero for Slurm
            and one for SGE.
    """
    scheduler = queue._environment.scheduler
    if scheduler not in ['slurm','sge']: raise ValueError('GEN_QE_ARRAY_SUBFILE: Slurm or SGE is required')
    jobdir, saves_reference = _validate_qe_array(computations, reference_wf)

    if scheduler == 'sge':
        task_ids = range(1,len(computations)+1)
        task_variable = 'SGE_TASK_ID'
        log_suffix = '.$JOB_ID.$TASK_ID'
        array_directive = f'#$ -t {task_ids[0]}-{task_ids[-1]}'
    else:
        task_ids = range(len(computations))
        task_variable = 'SLURM_ARRAY_TASK_ID'
        log_suffix = '_%A_%a'
        array_directive = f'#SBATCH --array={task_ids[0]}-{task_ids[-1]}'

    stdout_path = os.path.join(jobdir,job_name+log_suffix+'.stdout')
    stderr_path = os.path.join(jobdir,job_name+log_suffix+'.stderr')
    launch_command = _qe_launch_command(scheduler, launcher, exe, procs)

    save_wf = getattr(computations[0]._job.job_data,'save_wf',False)
    wf_prepare, wf_store = _gen_qe_array_wf_blocks(save_wf, reference_wf, saves_reference, debug=debug)

    if debug > 0: print(f'GEN_QE_ARRAY_SUBFILE: Writing {len(computations)} elements to {sub_path}')
    with open(sub_path, 'w') as sub:
        warning_signal = _write_qe_submission_header(sub, queue, job_name, stdout_path, stderr_path, procs, workdir=jobdir, debug=debug)
        print(array_directive, file=sub)
        _write_qe_array_tasks(sub, computations, task_ids, task_variable, save_wf, reference_wf, saves_reference)
        _write_qe_run(sub, queue, module, launch_command, '"$input_name"', '"$output_name"', wf_prepare, wf_store, warning_signal, atomic_output=True)
    os.chmod(sub_path, 0o755)
    return task_ids


def _validate_qe_array(computations: list, reference_wf: str | None) -> tuple[str,bool]:
    """Checks the array members and returns their directory and whether they save the reference."""
    if not computations: raise ValueError('GEN_QE_ARRAY_SUBFILE: At least one Computation is required')
    job    = computations[0]._job
    jobdir = os.path.abspath(computations[0].path)
    if any(comp._job is not job or comp.software != 'qe' or os.path.abspath(comp.path) != jobdir for comp in computations):
        raise ValueError('GEN_QE_ARRAY_SUBFILE: All elements must be QE Computations from the same Job and directory')
    if reference_wf is None: return jobdir, False

    saves_reference = computations[0].keyword == 'ref'
    if any((comp.keyword == 'ref') != saves_reference for comp in computations):
        raise ValueError('GEN_QE_ARRAY_SUBFILE: Submit the reference SCF separately from displaced SCFs')

    # QE finds the checkpoint under the prefix in the prepared input.
    expected_prefix = os.path.splitext(os.path.basename(reference_wf))[0]
    for comp in computations:
        prefix = None
        with open(comp.inp_path) as inp:
            for line in inp:
                name, _, value = line.partition('=')
                if name.strip() == 'prefix':
                    prefix = value.strip()
                    break
        if prefix != f"'{expected_prefix}'":
            raise ValueError(f"{comp.inp_path} --> Enable overwrite_inputs to use the reference prefix {expected_prefix!r}.")
    return jobdir, saves_reference


def _write_qe_array_tasks(sub, computations: list, task_ids: range, task_variable: str, save_wf: str | bool, reference_wf: str | None, saves_reference: bool) -> None:
    """Writes the Bash case block that maps scheduler task IDs to QE inputs and outputs."""
    import shlex

    print('\n# Select the QE input and output for this element', file=sub)
    if reference_wf is not None: print(f'wf_path={shlex.quote(reference_wf)}', file=sub)
    print(f'case "${{{task_variable}:-}}" in', file=sub)
    for index, comp in zip(task_ids,computations):
        selection = f'input_name={shlex.quote(comp.inp_name)}; output_name={shlex.quote(comp.out_name)}'
        if reference_wf is None and save_wf: selection += f'; wf_path={shlex.quote(comp.wf_path)}'
        if saves_reference or (reference_wf is None and save_wf): selection += f'; reuse_wf={int(_reuse_qe_wf(comp,save_wf))}'
        print(f'    {index}) {selection} ;;', file=sub)
    print('    *) echo "SCOPE: Missing or invalid job array index" >&2; exit 1 ;;', file=sub)
    print('esac', file=sub)
    print(f'echo "SCOPE: Array task ${task_variable} uses $input_name"', file=sub)


def _write_qe_submission_header(sub, queue, job_name, stdout_path, stderr_path, procs, workdir: str | None=None, debug: int=0) -> str:
    """Writes the QE scheduler directives and returns the signal used for time-limit handling."""
    import shlex
    from scope.submission import gen_job_priority_directive, gen_sge_time_directives, gen_slurm_time_directives
    scheduler = queue._environment.scheduler
    if scheduler not in ['slurm','sge']: return 'USR1'

    priority_directive = gen_job_priority_directive(queue._environment)
    print("#!/bin/bash", file=sub)
    if scheduler == 'slurm':
        print(f"#SBATCH -J {job_name}", file=sub)
        print(f"#SBATCH -e {shlex.quote(stderr_path)}", file=sub)
        print(f"#SBATCH -o {shlex.quote(stdout_path)}", file=sub)
        print(f"#SBATCH -p {queue.name}", file=sub)
        if priority_directive: print(priority_directive, file=sub)
        print("#SBATCH --nodes=1", file=sub)
        print(f"#SBATCH --ntasks={procs}", file=sub)
        print("#SBATCH --mem-per-cpu=1900MB", file=sub)
        print(gen_slurm_time_directives(queue), file=sub)
        if workdir: print(f"#SBATCH --chdir={shlex.quote(workdir)}", file=sub)
        return 'USR1'

    print("#$ -S /bin/bash", file=sub)
    print(f"#$ -N {job_name}", file=sub)
    print(f"#$ -o {shlex.quote(stdout_path)}", file=sub)
    print(f"#$ -e {shlex.quote(stderr_path)}", file=sub)
    print(f"#$ -q {queue.name}", file=sub)
    if priority_directive: print(priority_directive, file=sub)
    print(f"#$ -pe smp {procs}", file=sub)
    print(f"#$ -wd {shlex.quote(workdir)}" if workdir else "#$ -cwd", file=sub)
    time_directives, warning_signal = gen_sge_time_directives(queue, debug=max(debug-1,0))
    print(time_directives, file=sub)
    return warning_signal


def _qe_launch_command(scheduler, launcher, exe, procs):
    """Builds the pw.x launch command for the requested scheduler and processor count."""
    import shlex

    if launcher is None: launcher = 'srun' if scheduler == 'slurm' else 'mpirun'
    launcher_args = shlex.split(launcher)
    if not launcher_args: raise ValueError('GEN_QE_SUBFILE: Launcher cannot be empty')
    launcher_name = os.path.basename(launcher_args[0])
    if launcher_name == 'srun': launcher_args += ['-n', str(procs)]
    elif launcher_name in ['mpirun', 'mpiexec']: launcher_args += ['-np', str(procs)]
    launch_command = f'{shlex.join(launcher_args)} {shlex.quote(exe)}'
    if scheduler == 'slurm' and procs >= 128: launch_command += ' -pd .true.'
    return launch_command


def _write_qe_run(sub, queue, module, launch_command, input_arg, output_arg, wf_prepare, wf_store, warning_signal, atomic_output: bool=False):
    """Writes the shared QE execution steps from scratch setup through result return."""
    from scope.submission import gen_run_block

    # 1) Prepare an isolated directory inside the job scratch, for every QE run.
    print('', file=sub)
    print(f'module load {module}', file=sub)
    print('set OMP_NUM_THREADS=1', file=sub)
    print('ulimit -l unlimited', file=sub)
    print('', file=sub)
    print('# Prepare job scratch', file=sub)
    print('JOBDIR=$PWD', file=sub)
    print('SCRATCHDIR=$(mktemp -d "${TMPDIR:?}/scope.XXXXXX") || exit 1', file=sub)
    print('cd "$SCRATCHDIR" || exit 1', file=sub)
    print('echo "SCOPE: Running in $PWD"', file=sub)
    print(f'cp "$JOBDIR"/{input_arg} .', file=sub)

    # 2) Initialize the scratch input from a saved checkpoint when requested.
    if wf_prepare: print(wf_prepare, file=sub)

    # 3) Run QE with the scheduler's time-limit handling.
    print('', file=sub)
    print('# Run QE', file=sub)
    run_command = f'{launch_command} < {input_arg} > {output_arg}'
    print(gen_run_block(run_command, warning_signal=warning_signal, notify_time=getattr(queue,'notify_time',None)), file=sub)

    # 4) Preserve the wf. Stop only this copy block on failure, then return the output.
    if wf_store: print(wf_store, file=sub)

    # 5) Return the text output even when checkpoint storage failed.
    _write_qe_output_copy(sub, output_arg, atomic_output)
    if wf_store:
        print('''if [ "$wf_status" -ne 0 ]; then
    echo "SCOPE: Wavefunction copy failed; scratch retained: $SCRATCHDIR" >&2
    exit "$wf_status"
fi''', file=sub)

    # 6) Remove only the isolated directory created for this computation.
    print('''
# Remove computation scratch after copying results
if cd "$JOBDIR" && rm -rf -- "$SCRATCHDIR"; then
    echo "SCOPE: Removed scratch: $SCRATCHDIR"
else
    echo "SCOPE: Scratch cleanup failed: $SCRATCHDIR" >&2
    exit 1
fi''', file=sub)
    print('\nexit "$run_status"', file=sub)


def _write_qe_output_copy(sub, output_arg: str, atomic_output: bool) -> None:
    """Writes the commands that return the QE output to the computation directory."""
    print('\n# Return the text output', file=sub)
    if atomic_output:
        # A runner can register another array element while this copy is in progress.
        print('staged_output=$(mktemp "$JOBDIR/.scope-output.XXXXXX") || exit 1', file=sub)
        print(f'if ! cp -p {output_arg} "$staged_output" || ! mv -f -- "$staged_output" "$JOBDIR"/{output_arg}; then', file=sub)
        print('    rm -f -- "$staged_output"', file=sub)
    else:
        print(f'if ! cp -pr {output_arg} "$JOBDIR"; then', file=sub)
    print('    echo "SCOPE: Output copy failed; scratch retained: $SCRATCHDIR" >&2', file=sub)
    print('    exit 1', file=sub)
    print('fi', file=sub)

#############################
## Wavefunction Checkpoint ##
#############################
_REFERENCE_OUTPUT_DIGEST_FILENAME = '.scope-reference-output.sha256'

def gen_qe_wf_blocks(comp: object, debug: int=0) -> tuple[str,str]:
    """Returns the checkpoint initialization and storage commands for a single QE run.

    Each returned string is empty when its operation is disabled. Job storage
    reuses a checkpoint for continuations. Workflow storage also attempts reuse
    on the first run. An unavailable checkpoint leaves the atomic guess in use.
    """
    import shlex

    save_wf = getattr(comp._job.job_data,'save_wf',False)
    if not save_wf: return '', ''
    wf_arg = shlex.quote(comp.wf_path)
    prepare = _gen_qe_wf_prepare(wf_arg, shlex.quote(comp.inp_name), debug=debug) if _reuse_qe_wf(comp,save_wf) else ''
    return prepare, _gen_qe_wf_store(wf_arg, debug=debug)

def _reuse_qe_wf(comp, save_wf):
    """Reports whether a run should try its existing checkpoint."""
    return save_wf == 'workflow' or comp.is_update or comp.step > 1 or comp.run_number > 1

def _gen_qe_array_wf_blocks(save_wf: str | bool, reference_wf: str | None, saves_reference: bool, debug: int=0) -> tuple[str,str]:
    """Selects the checkpoint commands for an ordinary, reference or displaced array."""
    from textwrap import indent

    if reference_wf is not None and not saves_reference:
        return _gen_qe_wf_prepare('"$wf_path"', '"$input_name"', required=True, debug=debug), ''
    if reference_wf is None and not save_wf: return '', ''

    # An ordinary array can contain both fresh runs and continuations.
    prepare = _gen_qe_wf_prepare('"$wf_path"', '"$input_name"', debug=debug)
    prepare = f'if [[ "$reuse_wf" == 1 ]]; then\n{indent(prepare.strip(),"    ")}\nfi'
    reference_output = '"$output_name"' if saves_reference else None
    return prepare, _gen_qe_wf_store('"$wf_path"', reference_output=reference_output, debug=debug)

def _gen_qe_wf_prepare(wf_arg: str, input_arg: str, *, required: bool=False, debug: int=0) -> str:
    """Builds the Bash command that initializes the scratch input from a checkpoint.

    Arguments are formatted for Bash. A required reference checkpoint stops the run
    if initialization fails. Optional reuse falls back to the atomic guess.
    """
    import shlex
    import sys

    code = f'import sys; from scope.software.quantum_espresso.qe_input import prepare_qe_wf; prepared = prepare_qe_wf(sys.argv[1], sys.argv[2], debug={max(debug-1,0)})'
    if required: code += '; sys.exit(not prepared)'
    command = f'{shlex.quote(sys.executable)} -c {shlex.quote(code)} {wf_arg} {input_arg}'
    if not required: return f'\n# Prepare the saved wf; keep the atomic guess if unavailable\n{command}'
    return f'''\n# Initialize the displaced SCF from the reference checkpoint
if ! {command}; then
    echo "SCOPE: Could not initialize from reference wavefunction "{wf_arg} >&2
    cd "$JOBDIR" && rm -rf -- "$SCRATCHDIR"
    exit 1
fi'''

def _gen_qe_wf_store(wf_arg: str, *, reference_output: str | None=None, debug: int=0) -> str:
    """Builds the Bash command that saves the scratch checkpoint before returning the output."""
    import shlex
    import sys

    code = f'import sys; from scope.software.quantum_espresso.qe_input import store_qe_wf; store_qe_wf(sys.argv[1], sys.argv[2], reference_output=sys.argv[3] if len(sys.argv) > 3 else None, debug={max(debug-1,0)})'
    output_arg = f' {reference_output}' if reference_output is not None else ''
    return f'''\n# Save the QE checkpoint
WF_PATH={wf_arg}
wf_status=0
{shlex.quote(sys.executable)} -c {shlex.quote(code)} "$SCRATCHDIR/${{WF_PATH##*/}}" "$WF_PATH"{output_arg} || wf_status=$?
'''

def store_qe_wf(scratch_wf: str, wf_path: str, *, reference_output: str | None=None, debug: int=0) -> bool:
    """Installs a complete QE checkpoint from scratch in the computation directory.

    Checks a staged copy and removes pseudopotential copies before replacing
    the previous checkpoint. When reference_output is provided, records its
    checksum in the checkpoint. Returns False for missing or incomplete data.
    File operation failures propagate after attempting to restore the previous
    checkpoint.
    """
    import hashlib
    import shutil
    import sys
    from pathlib import Path
    from tempfile import mkdtemp

    scratch_wf = Path(scratch_wf)
    if not scratch_wf.is_dir():
        print(f'SCOPE: QE save directory not found: {scratch_wf}', file=sys.stderr)
        return False

    destination = Path(wf_path)
    staging     = Path(mkdtemp(prefix='.scope-wf.', dir=destination.parent))
    staged_wf   = staging / 'replacement.save'
    previous_wf = staging / 'previous'
    installed   = False
    try:
        # Validates the replacement before moving the currently available checkpoint.
        shutil.copytree(scratch_wf, staged_wf, symlinks=True)
        if not check_qe_wf(str(staged_wf), debug=debug): return False
        remove_qe_pseudopotentials(str(staged_wf), debug=debug)
        if reference_output is not None:
            with open(reference_output, 'rb') as output:
                digest = hashlib.file_digest(output, 'sha256').hexdigest()
            (staged_wf / _REFERENCE_OUTPUT_DIGEST_FILENAME).write_text(digest+'\n')

        # Rolls back the move if installing the new directory fails.
        if os.path.lexists(destination): destination.rename(previous_wf)
        try:
            staged_wf.rename(destination)
        except OSError:
            if os.path.lexists(previous_wf):
                try:
                    previous_wf.rename(destination)
                except OSError as exc:
                    raise OSError(f'Could not restore wavefunction to {destination}. Previous copy retained at {previous_wf}.') from exc
            raise
        installed = True
    finally:
        # Keeps the backup on disk if the filesystem also prevents restoration.
        if installed or not os.path.lexists(previous_wf): shutil.rmtree(staging)

    if debug > 0: print(f'STORE_QE_WF: saved {destination}')
    return True

def remove_qe_pseudopotentials(wf_path: str, debug: int=0) -> None:
    """Removes pseudopotential copies named in QE output XML from a staged .save folder.

    Only local basenames listed under output/atomic_species are removed, regardless
    of extension. Missing copies are ignored; XML and other files are retained.
    Called on the staged copy to keep the QE scratch files intact. File and
    XML errors stop publication before the previous checkpoint is moved.
    """
    from xml.etree import ElementTree

    root = ElementTree.parse(os.path.join(wf_path, 'data-file-schema.xml')).getroot()
    removed = 0
    for item in root.findall('./{*}output/{*}atomic_species/{*}species/{*}pseudo_file'):
        name = os.path.basename((item.text or '').strip())
        if not name: continue
        path = os.path.join(wf_path, name)
        if os.path.isfile(path) or os.path.islink(path):
            os.remove(path)
            removed += 1
    if debug > 0: print(f"REMOVE_QE_PSEUDOPOTENTIALS: removed {removed} local copies from {wf_path}")

def check_qe_wf(wf_path: str, debug: int=0) -> bool:
    """Checks the basic completeness of a collected QE .save directory.

    Reads data-file-schema.xml and requires readable, nonempty density and orbital
    files for every k-point/spin channel, in one consistent .dat or .hdf5 format.
    Requires occup.txt for DFT+U and paw.txt for PAW when identified in the metadata.
    Pseudopotential copies are optional; SCOPE supplies them through pseudo_dir.
    Legacy/distributed saves are unsupported. Returns only a Boolean; explanations
    are printed when debug > 0. Files are opened read-only and only one byte of
    each binary file is read. This does not validate binary contents, SCF convergence,
    the electronic state or compatibility with a receiving computation/QE build.
    """
    from xml.etree import ElementTree

    if wf_path is None or not os.path.isdir(wf_path):
        if debug > 0: print(f"CHECK_QE_WF: save directory not found: {wf_path}")
        return False

    try:
        root  = ElementTree.parse(os.path.join(wf_path, 'data-file-schema.xml')).getroot()
        bands = root.find('./{*}output/{*}band_structure')
        if root.tag.rsplit('}',1)[-1] != 'espresso' or bands is None: raise ValueError('QE output band metadata is missing')
        nks       = int(bands.findtext('{*}nks', default='0'))
        lsda      = bands.findtext('{*}lsda', default='').strip().lower()
        collected = bands.findtext('{*}wf_collected', default='').strip().lower()
        if nks < 1: raise ValueError('Invalid or missing k-point count')
        if lsda not in ['true', 'false', '1', '0']: raise ValueError('Invalid or missing spin-channel flag')
        if collected not in ['true', '1']: raise ValueError('Metadata does not identify collected wavefunctions')
        if len(bands.findall('{*}ks_energies')) != nks: raise ValueError('K-point metadata is incomplete')

        # QE XML counts physical k-points; collinear LSDA needs up and down files for each.
        prefixes = ['wfcup', 'wfcdw'] if lsda in ['true', '1'] else ['wfc']
        binaries = ['charge-density'] + [f'{prefix}{idx}' for prefix in prefixes for idx in range(1,nks+1)]
        auxiliary = []
        if root.find('./{*}output/{*}dft/{*}dftU') is not None: auxiliary.append('occup.txt')
        paw = root.findtext('./{*}output/{*}algorithmic_info/{*}paw', default='false').strip().lower()
        if paw not in ['true', 'false', '1', '0']: raise ValueError('Invalid PAW flag')
        if paw in ['true', '1']: auxiliary.append('paw.txt')
        for name in auxiliary:
            with open(os.path.join(wf_path, name), 'rb') as data:
                if not data.read(1): raise ValueError(f'{name} is empty')

        # A QE build reads one binary format; accepting a mixture would hide missing files.
        failures = []
        for extension in ['.dat', '.hdf5']:
            try:
                for name in binaries:
                    with open(os.path.join(wf_path, name+extension), 'rb') as data:
                        if not data.read(1): raise ValueError(f'{name+extension} is empty')
            except (OSError, ValueError) as exc:
                failures.append(str(exc))
                continue
            if debug > 0: print(f"CHECK_QE_WF: required files present and nonempty ({nks} k-points, {extension}): {wf_path}")
            return True
        if debug > 0: print(f"CHECK_QE_WF: no complete binary file set: {'; '.join(failures)}")
        return False
    except (OSError, ValueError, ElementTree.ParseError) as exc:
        if debug > 0: print(f"CHECK_QE_WF: {exc}")
        return False

def check_qe_reference_wf(wf_path: str, out_path: str, debug: int=0) -> bool:
    """Checks checkpoint completeness and matches its recorded checksum to the QE output.

    Returns False when the checkpoint or checksum is missing or the output
    differs. The runner checks SCF convergence separately.
    """
    import hashlib
    from pathlib import Path

    if not check_qe_wf(wf_path, debug=max(debug-1,0)): return False
    try:
        expected = (Path(wf_path) / _REFERENCE_OUTPUT_DIGEST_FILENAME).read_bytes().strip()
        with open(out_path, 'rb') as output:
            return hashlib.file_digest(output, 'sha256').hexdigest().encode('ascii') == expected
    except OSError:
        return False

def prepare_qe_wf(wf_path: str, inp_path: str, debug: int=0) -> bool:
    """Copies a saved QE wf beside a generated scratch input and enables file initialization.

    Expects an input using the checkpoint prefix, outdir='./' and SCOPE's
    atomic defaults. Copies the checkpoint beside the scratch input and
    sets startingpot and startingwfc to 'file'. Returns False on failure
    and preserves the original input. The scratch checkpoint destination
    must be absent before preparation.
    """
    import shutil
    import tempfile

    if not check_qe_wf(wf_path, debug=max(debug - 1,0)):
        if debug > 0: print(f"PREPARE_QE_WF: no complete saved wavefunction at {wf_path}")
        return False
    inp_path = os.path.abspath(inp_path)
    wf_name  = os.path.basename(os.path.normpath(wf_path))
    target   = os.path.join(os.path.dirname(inp_path), wf_name)
    if os.path.lexists(target):
        if debug > 0: print(f"PREPARE_QE_WF: scratch destination already exists: {target}")
        return False

    copy_started = False
    temporary    = None
    try:
        # Validates the input before copying the checkpoint into scratch.
        with open(inp_path, 'r') as inp:
            text = _qe_input_with_file_guess(inp.read(), os.path.splitext(wf_name)[0])
        copy_started = True
        shutil.copytree(wf_path, target)
        if not check_qe_wf(target, debug=max(debug - 1,0)): raise ValueError('Copied wf is incomplete')

        # Installs the edited input only after the scratch checkpoint passes validation.
        with tempfile.NamedTemporaryFile(mode='w', dir=os.path.dirname(inp_path), delete=False) as inp:
            temporary = inp.name
            inp.write(text)
        os.replace(temporary, inp_path)
    except (OSError, ValueError) as exc:
        if copy_started: shutil.rmtree(target, ignore_errors=True)
        if debug > 0: print(f"PREPARE_QE_WF: {exc}")
        return False
    finally:
        if temporary is not None and os.path.isfile(temporary): os.remove(temporary)
    if debug > 0: print(f"PREPARE_QE_WF: initialized from {wf_path}")
    return True

def _qe_input_with_file_guess(text: str, prefix: str) -> str:
    """Rewrites a SCOPE-generated input to read the density and orbitals from scratch."""
    expected = {'prefix': f"'{prefix}'", 'outdir': "'./'", 'startingpot': "'atomic'", 'startingwfc': "'atomic+random'"}
    lines = text.splitlines(keepends=True)
    settings = {}
    error = 'Input does not use the expected prefix, outdir and atomic defaults'
    for index, line in enumerate(lines):
        key, separator, value = line.partition('=')
        key = key.strip()
        if separator and key in expected:
            if key in settings or value.strip() != expected[key]: raise ValueError(error)
            settings[key] = index
    if settings.keys() != expected.keys(): raise ValueError(error)
    for key in ['startingpot','startingwfc']:
        index = settings[key]
        lines[index] = lines[index].replace(expected[key], "'file'")
    return ''.join(lines)

#####################
## Other Functions ##
#####################
def get_label_spin_pairs(source: object, debug: int=0):
    if not hasattr(source,"atoms"): source.set_atoms(debug=debug)
    pairs = []
    for at in source.atoms:
        if tuple([at.label,at.spin]) not in pairs: pairs.append(tuple([at.label,at.spin]))
    if debug > 0: print(f"GET_LABEL_SPIN_PAIRS. Pairs of label-spin found: {pairs}")
    return pairs

def get_qe_species_labels(species: list) -> dict:
    """Assigns a QE atom label to each (element, spin) pair in the input.

    Zero spin uses the element symbol. Positive single-digit spins keep their
    usual suffix. Other spins use a free digit so labels fit QE's three
    characters and can be used before the hyphen in a HUBBARD card.
    """
    labels = {(element,spin): f"{element}{int(spin)}" if spin else element for element,spin in species if spin in range(10)}
    for element, spin in species:
        if (element,spin) in labels: continue
        for digit in "1234567890":
            label = element + digit
            if label not in labels.values():
                labels[element,spin] = label
                break
        else: raise ValueError(f"GEN_QE_INPUT: No unused numeric species label for {element} with spin {spin}")
    return labels

######
def get_pp(elem: str, path: str):
    import json
    try: 
        with open(path+"config.json", 'r') as cfg:
            data = json.load(cfg)
            elemdata = data[elem]
            pp_name = elemdata["filename"]
            cutoff_wfc = elemdata["cutoff_wfc"]
            cutoff_rho = elemdata["cutoff_rho"]
    except Exception as exc: 
        raise ValueError(f"GET_PP: error reading JSON or parsing element {elem}. Printing Exception \n {exc}")
    return pp_name, cutoff_wfc, cutoff_rho

################
### QE Setup ###
################
def check_qe_launcher(module: str, scheduler: str='slurm', debug: int=0) -> dict:
    """Inspects QE's executable, MPI libraries, and possible external launchers.

    Returns:
        Static availability, probe results, MPI clues, launcher candidates, and
        warnings and a preferred launcher. Preference is not runtime validation.

    Open MPI prioritizes mpirun, then mpiexec, then direct Slurm launch. Intel
    MPI prioritizes Slurm PMI-2 when available. Other/unknown implementations
    prefer mpirun/mpiexec before direct Slurm launch; site settings may override.

    Only inspection commands run. Static executables and wrapper scripts can
    hide MPI dependencies; launcher version output does not establish a match
    with pw.x. No allocation, MPI ranks, or QE calculations are started.
    """
    from scope.classes_environment import run_module_checks

    commands = {
        'executable': 'command -v pw.x',
        'libraries': 'qe_executable=$(command -v pw.x) && command -v ldd >/dev/null && ldd "$qe_executable"',
        'mpirun': 'command -v mpirun && mpirun --version',
        'mpiexec': 'command -v mpiexec && mpiexec --version',
    }
    if scheduler == 'slurm': commands['slurm_mpi'] = 'srun --mpi=list'
    checks = run_module_checks(module, commands, debug=max(debug - 1, 0))
    # 0) Check that the module loads and pw.x is available.
    module_check  = checks.get('module')
    executable    = checks.get('executable')
    libraries     = checks.get('libraries')
    slurm_mpi     = checks.get('slurm_mpi')
    status        = 'inconclusive'
    mpi_libraries = []
    mpi_family    = None
    launchers     = []
    warnings      = []
    if module_check is None or not module_check.ok:
        warnings.append('Module check failed; verify Bash module setup.')
    else:
        if executable is not None:
            status = 'available' if executable.ok else 'unavailable'
            if not executable.ok: warnings.append('pw.x not found.')

        # 1) Identify MPI clues from dependencies, not the module name.
        if libraries is not None and libraries.ok:
            for line in libraries.stdout.splitlines():
                if any(word in line.lower() for word in ['libmpi', 'libmpich', 'libpmi']): mpi_libraries.append(line.strip())
            library_text = '\n'.join(mpi_libraries).lower()
            if 'openmpi' in library_text or 'open-mpi' in library_text: mpi_family = 'Open MPI'
            elif 'intel' in library_text and 'libmpi' in library_text: mpi_family = 'Intel MPI'
            elif 'mpich' in library_text: mpi_family = 'MPICH-family'
            if 'not found' in libraries.stdout: warnings.append('Unresolved shared libraries.')
            if not mpi_libraries: warnings.append('MPI libraries not visible; build type unknown.')
            elif mpi_family is None: warnings.append('MPI implementation unknown.')
        else: warnings.append('Dependencies unavailable; check ldd, static build, or wrapper.')

        # 2) Collect launcher candidates. Compatibility remains untested.
        for launcher in ['mpirun', 'mpiexec']:
            launcher_check = checks.get(launcher)
            if launcher_check is not None and launcher_check.ok: launchers.append(launcher)
        if slurm_mpi is not None and slurm_mpi.ok:
            plugins = slurm_mpi.stdout.split()
            if 'pmix' in plugins and mpi_family in [None, 'Open MPI', 'MPICH-family']: launchers.append('srun --mpi=pmix')
            if 'pmi2' in plugins and mpi_family in [None, 'Intel MPI', 'MPICH-family']: launchers.append('srun --mpi=pmi2')
        elif scheduler == 'slurm': warnings.append('Slurm MPI plugins unknown.')
        if not launchers: warnings.append('No launcher candidates found.')
    if 'session' in checks: warnings.append('Inspection incomplete.')

    # 3) Rank candidates and choose a default only when pw.x is available.
    if mpi_family == 'Intel MPI' and 'srun --mpi=pmi2' in launchers:
        launchers.remove('srun --mpi=pmi2')
        launchers.insert(0, 'srun --mpi=pmi2')
    preferred_launcher = launchers[0] if status == 'available' and launchers else None
    if debug > 0:
        for name, check in checks.items(): print(f'CHECK_QE: {name}: {"OK" if check.ok else "FAILED"}')
    return {'module': module, 'status': status, 'runtime_validated': False, 'checks': checks, 'mpi_libraries': mpi_libraries, 'mpi_family': mpi_family, 'launcher_candidates': launchers, 'launcher': preferred_launcher, 'warnings': warnings}
