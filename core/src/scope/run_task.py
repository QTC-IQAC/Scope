"""Processes tasks for a SCOPE System, from Job setup through registration and submission."""
import os

import numpy as np
from scope.classes_input import interpret_workflow_from_user, set_input_data, set_job_data
from scope.read_write import load_binary
from scope.submission import submit_job_array

COMPUTATION_PROGRESS_THRESHOLD = 100

########
def run_task(sys_path: str, inp_paths: list, global_env: str | object, handle_errors: bool=False, debug: int=0) -> str:
    """Processes tasks for a given System

    Parameters:
        sys_path (str): Path of a stored System file.
        inp_paths (list): SCOPE task files, processed in order.
        global_env (str | object): Environment file or loaded Environment.
        handle_errors (bool): Allows automatic handling of failed outputs and same-run retries.
        debug (int): At 1, prints a numbered trace, a summary for each findiff
            Job, and a final recap. Higher levels include individual findiff
            Computations and details from parser and queue checks.

    Returns:
        str: Unresolved failures or exhausted recovery strategies.

    New Computations might be created, and are processed during the same invocation.
    """
    if debug > 0: print('##################\n- Starting SCOPE -\n##################\n')

    # 1) Checks whether the System is ready to run.
    # 1.1) Verifies that the System, Environment and task files are available.
    if not verify_files(sys_path, global_env, inp_paths, debug=debug): raise ValueError('RUN_TASK: File verification failed')

    # 1.2) Checks the branch markers before loading the System.
    # A bare filename has no directory component for the detailed trace.
    status_debug = debug if os.path.dirname(sys_path) else 0
    if not verify_status(sys_path, inp_paths, debug=status_debug):
        if debug > 0:
            print(f'RUN_TASK, step 0.2: Skipping {sys_path}.')
            system_name = os.path.splitext(os.path.basename(sys_path))[0]
            print_run_recap(system_name, len(inp_paths), set(), '', skip_reason='No requested branch is active.')
        return ''

    # 1.3) Loads the saved System.
    system = load_binary(sys_path)
    if debug > 0: print(f'RUN_TASK, step 0.3: Loaded System {system.name} from {sys_path}')

    # 1.4) Loads the Environment if the caller supplied a path.
    if isinstance(global_env,str):
        if debug > 0: print(f'RUN_TASK, step 0.4: Loading Environment from {global_env}')
        global_env = load_binary(global_env)

    # 1.5) Checks the paths recorded by the System and Environment.
    if not verify_paths(global_env, system, debug=debug): raise ValueError('RUN_TASK: Path verification failed')
    report = ''
    saved_to = None
    unavailable_branches = set()
    jobs_seen = set()
    jobs_evaluated = set()
    stored_jobs = []

    # 2) Reads each task and selects its branch and workflows.
    for task_number, inp_path in enumerate(inp_paths,1):
        # 2.1) Reads the task options, Job settings and QC settings.
        if debug > 0:
            print(f'\n#####################\n- Starting JOB {task_number}/{len(inp_paths)} -\n#####################')
            print(f'RUN_TASK, step 1.1: Task file: {inp_path}')
        _, options, job_data, qc_data = set_input_data(inp_path, debug=max(debug-1,0))

        # 2.2) Applies the task's resource settings to the Environment.
        global_env.read_job_specs(inp_path, debug=max(debug-1,0))

        # 2.3) Limits local runs to registration.
        if global_env.scheduler == 'local':
            if debug > 0: print('RUN_TASK, step 1.3: Local environment. Submission disabled.')
            options._mod_attr('want_submit',False)
            options._mod_attr('overwrite_inputs',False)
            options._mod_attr('overwrite_logs',False)

        # 2.4) Resolves the branch and checks its computation directory.
        exists, branch = system.find_branch(job_data.branch)
        if not exists:
            if debug > 0: print(f'RUN_TASK, step 1.4: Creating branch {job_data.branch!r}')
            branch = system.add_branch(job_data.branch)
        if not os.path.isdir(branch.path):
            if branch.name not in unavailable_branches:
                message = (
                    f"Skipped {system.name}/{branch.name}: branch folder not found: {branch.path}\n"
                    "Check whether it was moved or renamed; restore the folder to resume.\n"
                    "To restart this branch, run in Python:\n"
                    "    from scope.read_write import load_binary\n"
                    f"    system = load_binary({sys_path!r})\n"
                    f"    system.remove_branch({branch.name!r})\n"
                    "    system.save()\n"
                    "Then relaunch the SCOPE tasks.\n"
                )
                if debug > 0: print('RUN_TASK, step 1.4: Branch folder missing.')
                print(message,end='')
                report += message
                unavailable_branches.add(branch.name)
            continue

        # 2.5) Selects Workflows by source name.
        if debug > 0: print(f'RUN_TASK, step 1.5: Workflow selection: {job_data.workflow!r}')
        # 3) Resolves and processes the Job in each selected Workflow.
        for name in interpret_workflow_from_user(system, job_data, debug=debug):
            # 3.1) Finds or creates the Workflow for the selected source.
            if debug > 0: print(f'\nRUN_TASK, step 2.0: Workflow {name!r} in branch {branch.name!r}')
            exists, workflow = branch.find_workflow(name)
            if not exists:
                workflow = branch.add_workflow(name)
                system.should_save = True
            if workflow is None:
                raise ValueError(f'RUN_TASK: Could not create workflow for source {name!r}')

            # 3.2) Resolves the task's Job inside the Workflow.
            if debug > 0: print(f'RUN_TASK, step 2.1: Job {job_data.job!r}')
            exists, job = workflow.find_job(job_data=job_data)

            # 3.3) Creates the Job or refreshes its settings.
            if not exists:
                if debug > 0: print('RUN_TASK, step 2.2: Creating Job from task settings.')
                job = workflow.add_job(job_data)
                system.should_save = True
            if debug > 0:
                jobs_seen.add(job)

            # Stored Jobs are Skipped.
            if getattr(job,'is_stored',False):
                if debug > 0: print(f'RUN_TASK, step 2.2: {job.name!r} is stored. Skipping setup (isregistered={job.isregistered}, isfinished={job.isfinished}, isgood={job.isgood}).')
                continue

            if exists:
                if debug > 0: print('RUN_TASK, step 2.2: Checking stored Job settings.')
                job.check_job_data(inp_path=inp_path, debug=debug)

            # 3.4) Checks the Job's requisites and constrains before setup.
            if not job.check_requisites(debug=max(debug-1,0)):
                if debug > 0:
                    if not job.requisites_fulfilled: print(f'RUN_TASK, step 2.3: Waiting for required Jobs: {job.requisites}')
                    if not job.constrains_fulfilled: print(f'RUN_TASK, step 2.3: Skipped by Job constraints: {job.constrains}')
                continue
            if debug > 0:
                print('RUN_TASK, step 2.3: Requisites passed.')
                print(f'RUN_TASK, step 2.4: Setting up computations (job_setup={job.job_setup!r}).')

            # 3.5) Sets up the Computations, registers results and handles pending work.
            evaluated, message = job.process(qc_data, inp_path, global_env, options, handle_errors=handle_errors, debug=debug)
            report += message
            if not evaluated: continue
            if debug > 0: jobs_evaluated.add(job)
            if getattr(job,'is_stored',False): stored_jobs.append(job)

        # 4) Updates the branch status after processing all selected Workflows.
        branch.register(debug=max(debug-1,0))

        # 5) Saves pending changes and removes verified originals from the Job directories.
        if getattr(system,'should_save',False):
            # 5.1) Saves the System with the new Job results and storage flags.
            system.save()
            saved_to = None if system.should_save else system.system_file

            # 5.2) After a successful save, deletes originals that match their archived copies.
            if not system.should_save:
                for job in stored_jobs:
                    try:
                        job.remove_stored_files(debug=debug)
                    except (OSError, ValueError) as exc:
                        report += f'{job.path} --> Could not remove original files for archived Job {job.name!r}: {exc}\n'
                stored_jobs.clear()

    # 6) Reports the outcome across the requested tasks.
    if debug > 0:
        print_run_recap(system.name, len(inp_paths), jobs_evaluated, report, skipped_jobs=len(jobs_seen-jobs_evaluated), saved_to=saved_to)
    return report

#####################
# Report formatting #
#####################
def print_inside_heading(heading: str) -> None:
    """Prints a heading between horizontal rules."""
    border = '-' * 74
    print(f'\n{border}\n{heading}\n{border}')

######
def print_run_recap(system_name: str, task_count: int, jobs: set, report: str, *, skipped_jobs: int=0, skip_reason: str='', saved_to: str | None=None) -> None:
    """Summarizes the Jobs evaluated during this invocation and includes the path of a successful task save."""
    print_inside_heading(f'RUN_TASK: Summary for {system_name}')
    print(f'    Task files supplied: {task_count}.')
    if skip_reason:
        print(f'    {skip_reason}')
        return

    finished   = sum(job.isfinished for job in jobs)
    successful = sum(job.isfinished and job.isgood for job in jobs)
    print(f'    Jobs evaluated: {len(jobs)}. Successful: {successful}. Unfinished: {len(jobs)-finished}.')
    if finished > successful: print(f'    Jobs finished without passing their checks: {finished-successful}.')
    if skipped_jobs: print(f'    Jobs skipped before setup: {skipped_jobs}.')
    if report: print('    See the returned report for items that need attention.')
    else:      print('    No follow-up messages in the report.')
    if saved_to: print(f'    Saved to {saved_to}')

######
def print_findiff_summary(job: object, array_computations: list | None, active_count: int, initial_attempts: int, registered_before: set) -> None:
    """Summarizes finite-difference progress for one pass through the Job."""
    workflow    = job._workflow
    branch      = workflow._branch
    expected    = 6*len(job.source.labels)+1
    converged   = {comp.keyword for comp in job.computations if not comp.has_update and comp.isregistered and comp.isgood and comp.input_exists and comp.output_exists and getattr(comp,'forces',None) is not None}
    registered  = sum(comp.isregistered and comp not in registered_before for comp in job.computations)
    retries     = len(job.computations)-initial_attempts
    print_inside_heading(f'RUN_TASK: Finite-differences Summary for {branch._system.name} -> {branch.name} -> {workflow.name} -> {job.name}')
    print(f'    Converged points with forces: {len(converged):,}/{expected:,}. Outputs registered this pass: {registered:,}. Retry attempts added: {retries:,}.')
    if array_computations is None: print('    Submission is disabled for this pass.')
    else:                          print(f'    Ready to submit: {len(array_computations):,}. Queued or running: {active_count:,}.')
    if job.isfinished and job.isgood: print(f'    VNMs available on State {job.fstate!r}.')

######
def print_findiff_capacity(environment: object, active_jobs: int, active_cores: int, deferred: int) -> None:
    """Reports queue usage against the task limits and work deferred by those limits."""
    max_jobs  = getattr(environment,'max_jobs',None)
    max_procs = getattr(environment,'max_procs',None)
    jobs  = str(active_jobs) if max_jobs is None else f'{active_jobs}/{max_jobs}'
    cores = str(active_cores) if max_procs is None else f'{active_cores}/{max_procs}'
    print(f'    Queue usage: {jobs} job slots, {cores} cores.')
    print(f'    Each Computation requests {environment.requested_procs} cores.')
    if deferred: print(f'    Waiting for job or core capacity. Computations deferred: {deferred}.')

############################
## Finite-difference Jobs ##
############################
def submit_or_archive_findiff(job: object, array_computations: list | None, environment: object, options: object, active_jobs: dict, active_count: int, initial_attempts: int, registered_before: set, debug: int=0) -> str:
    """Submits eligible finite-difference computations or archives a completed Job.

    If displaced computations need the reference wavefunction, submits the
    reference SCF first. Archives the files and releases the Computation
    objects when the Job has succeeded and no active submissions were found.
    Prints progress when debug is enabled and returns any follow-up messages.
    """
    report = ''

    # 1) Holds displaced points until the requested reference checkpoint is usable.
    reference_wf = None
    if array_computations and getattr(job.job_data,'save_wf',False) in (True,'job'):
        reference_wf = job.get_wf_path(keyword='ref')
        array_computations, message = select_findiff_array_members(job, array_computations, reference_wf, debug=debug)
        report += message

    # 2) Reports newly registered points, retries and the remaining work.
    if debug > 0:
        print_findiff_summary(job, array_computations, active_count, initial_attempts, registered_before)

    # 3) Submits the eligible points within the queue and core limits.
    if array_computations:
        return report+submit_findiff_arrays(job, array_computations, environment, options, active_jobs, reference_wf=reference_wf, debug=debug)

    # 4) Archives a completed Job once its attempts are out of the queue.
    if job.isgood and job.isfinished and active_count == 0:
        if debug > 0 and initial_attempts >= COMPUTATION_PROGRESS_THRESHOLD:
            print(f'    Archiving files for {len(job.computations):,} computation attempts. This may take a while.', flush=True)
        try:
            job.store_computations(debug=debug)
        except (OSError, ValueError) as exc:
            report += f'{job.path} --> Could not store {job.name!r}: {exc}\n'
    return report


def select_findiff_array_members(job: object, computations: list, reference_wf: str, debug: int=0) -> tuple[list,str]:
    """Releases displaced SCFs once the current reference has a usable checkpoint."""
    from copy import deepcopy
    from scope.software.quantum_espresso.qe_input import check_qe_reference_wf

    # 1) Submits the latest reference attempt by itself when it is ready.
    reference = max((comp for comp in job.computations if comp.keyword == 'ref'), key=lambda comp: (comp.step,comp.run_number))
    if reference in computations:
        if debug > 0: print('    Submitting the reference SCF before the displaced SCFs.')
        return [reference], ''

    # 2) Waits for the reference SCF to converge and register its energy and forces.
    finished = not reference.has_update and reference.isregistered and reference.isfinished and reference.isgood and reference.input_exists and reference.output_exists
    if not finished or getattr(reference,'forces',None) is None or getattr(reference,'energy',None) is None:
        if debug > 0: print('    Waiting for a converged reference SCF before submitting displaced SCFs.')
        return [], ''

    # 3) Releases the displaced points once the checkpoint matches that attempt.
    if check_qe_reference_wf(reference_wf, reference.out_path, debug=max(debug-1,0)):
        return computations, ''

    # 4) Gives an existing reference calculation one extra run to save its checkpoint.
    origin = 'findiff_reference_wf'
    if any(comp.keyword == 'ref' and getattr(comp,'origin',None) == origin for comp in job.computations):
        return [], f'{reference.out_path} --> No usable wavefunction was saved by this reference SCF. The displaced SCFs are waiting for its checkpoint.\n'
    ref_with_wf = job.add_computation(deepcopy(reference.qc_data), reference.step, reference.path, comp_keyword='ref', is_update=True)
    ref_with_wf.origin = origin
    ref_with_wf.set_paths()
    reference.has_update = True
    job.isregistered = False
    job._workflow.isregistered = False
    job._workflow._branch._system.should_save = True
    if debug > 0: print('    Submitting a new reference SCF to save its wavefunction.')
    return [ref_with_wf], ''


def submit_findiff_arrays(job: object, computations: list, environment: object, options: object, active_jobs: dict, *, reference_wf: str | None=None, debug: int=0) -> str:
    """Prepares and submits eligible finite-difference SCFs in job arrays.

    Limits each array by the task setting and the cluster's array limit.
    Counts the current queue elements against the task's job and CPU budgets.
    Assigns resources before preparing inputs. Saves the System after each
    accepted array with the element ID assigned to each Computation.

    Returns:
        str: Submission issue, or an empty string after submitting available work.
    """
    from tempfile import mkstemp
    from scope.findiff import prepare_findiff_input
    from scope.software.quantum_espresso.qe_input import gen_qe_array_subfile

    # 1) Determines the maximum number of points per array.
    array_size = environment.max_array_size
    if not hasattr(environment,'job_array_max_size'):
        environment.read_job_array_max_size(debug=max(debug-1,0))
    cluster_limit = environment.job_array_max_size
    if cluster_limit is not None: array_size = min(array_size,cluster_limit)
    if array_size == 0: return f'{job.path} --> Job arrays are disabled on this cluster.\n'

    # 2) Works out how many points the current job and core limits allow.
    procs = environment.requested_procs
    if procs < 1: return f'{job.path} --> A findiff array requires at least one core per Computation.\n'
    active_cores = sum(cores for cores,_,_ in active_jobs.values())
    max_jobs  = getattr(environment,'max_jobs',None)
    max_procs = getattr(environment,'max_procs',None)
    count = len(computations)
    if max_jobs is not None:  count = min(count,max_jobs-len(active_jobs))
    if max_procs is not None: count = min(count,(max_procs-active_cores)//procs)
    count = int(count)
    if debug > 0: print_findiff_capacity(environment, len(active_jobs), active_cores, len(computations)-max(count,0))
    if count <= 0: return ''

    # 3) Prepares and submits the selected points in batches.
    if debug > 0 and count >= COMPUTATION_PROGRESS_THRESHOLD:
        print(f'    Preparing {count:,} input files for job arrays. This may take a while.', flush=True)
    system = job._workflow._branch._system
    job_name = f'{system.name}_{job.source.name}_{job.name}'
    id_separator = '.' if environment.scheduler == 'sge' else '_'
    for start in range(0,count,array_size):
        # 3.1) Assigns resources and writes the inputs for this batch.
        members = computations[start:min(start+array_size,count)]
        queue = environment.get_best_queue(debug=max(debug-1,0))
        if queue is None: return f'{job.path} --> No available partition for the findiff array.\n'
        for comp in members:
            comp.add_submission_init(nprocs=procs, queue=queue)
            if reference_wf is not None:
                comp.wf_path = reference_wf
                comp.wf_name = os.path.basename(reference_wf)
            prepare_findiff_input(comp, overwrite=options.overwrite_inputs, debug=debug if debug > 1 else 0)

        # 3.2) Writes and submits the scheduler script.
        descriptor, sub_path = mkstemp(prefix=f'{job_name}.array-',suffix='.sub',dir=job.path)
        os.close(descriptor)
        try:
            task_ids = gen_qe_array_subfile(members, sub_path, job_name, queue, module=environment.qe_module, procs=procs, launcher=getattr(environment,'qe_launcher',None), reference_wf=reference_wf, debug=debug)
        except ValueError as exc:
            os.remove(sub_path)
            return f'{exc}\n'
        try:
            array_id = submit_job_array(sub_path, environment)
        except RuntimeError as exc:
            return f'{job.path} --> {exc}\n'
        # 3.3) Saves the scheduler's element IDs before submitting another batch.
        for task_id, comp in zip(task_ids,members):
            comp.job_id = f'{array_id}{id_separator}{task_id}'
        system.should_save = True
        system.save()
        print(f'Submitted {environment.scheduler.upper()} array {array_id} for {job_name} ({len(members)} Computations)')
        if system.should_save:
            return f'{system.system_file} --> Could not save the Computation IDs for array {array_id}.\n'
    return ''

###################
## Other Methods ##
###################
def handle_pending_computation(comp: object, environment: object, options: object, *, array_computations: list | None=None, debug: int=0) -> str:
    """Checks whether a Computation can be submitted.

    Queues the attempt for an array when collecting finite differences.
    Other submissions use comp.run() for resource selection and submission.
    Skips when submission is disabled or a later run exists.
    Preceding steps with the same keyword must have their
    input/output files and be registered and finished.
    A queued/running attempt waits unless options.ignore_submitted=True.

    Returns:
        str: A report message, which can be '' if no issues are found.
    """
    # 1) Checks that this attempt is current and submission is enabled.
    if comp.has_update:
        if debug > 0: print('    Output missing for a superseded run. Skipping submission.')
        return ''
    if not options.want_submit:
        if debug > 0: print('    Output pending. Submission is disabled.')
        return ''

    # 2) Waits for preceding steps with the same keyword to finish and register.
    if comp.step > 1:
        previous_steps = {}
        for previous in comp._job.computations:
            if previous.keyword == comp.keyword and previous.step < comp.step:
                latest = previous_steps.get(previous.step)
                if latest is None or previous.run_number > latest.run_number: previous_steps[previous.step] = previous
        waiting_step = None if comp.step-1 in previous_steps else comp.step-1
        for previous in previous_steps.values():
            previous.check_files()
            if not previous.input_exists or not previous.output_exists or not previous.isregistered or not getattr(previous,'isfinished',False) or previous.has_update:
                waiting_step = previous.step if waiting_step is None else min(waiting_step,previous.step)
        if waiting_step is not None:
            if debug > 0: print(f'    Waiting for step {waiting_step} to finish and register.')
            return ''

    # 3) Collects array attempts. The array writer resolves their input geometry.
    if array_computations is not None:
        if debug > 0: print(f'    Adding {comp.inp_name} to the findiff submission list.')
        array_computations.append(comp)
        return ''

    # 4) Checks the queue and geometry before submitting an individual attempt.
    comp.check_submission_status(environment, debug=max(debug-1,0))
    if comp.isrunning and not options.ignore_submitted:
        if debug > 0: print('    Already queued or running. Waiting for output.')
        return ''

    if not comp.verify_state(comp.qc_data.istate):
        return f"Retry pending for {comp.out_path} --> Initial state '{comp.qc_data.istate}' is missing or lacks geometry.\n"

    if debug > 0: print(f'    Requesting submission from State {comp.qc_data.istate!r}.')
    comp.run(environment, options, debug=debug)
    # Marks the System for saving, even when submission fails, so that the new run number is recorded.
    comp._job._workflow._branch._system.should_save = True
    return ''


def handle_continuation(comp: object, environment: object, options: object, registration_worked: bool, handle_errors: bool=False, *, array_computations: list | None=None, debug: int=0) -> str:
    """Evaluates recovery, optimization continuations and failed-output handling.

    Selects SCF recovery when comp.status is no_scf_convergence. Other recovery
    functions check whether they apply and supply their own reports.
    Creates or finds the recovery run before deciding whether to archive the
    failed output. If that run exists, keeps the previous run's output under
    its original filename. Aborted Computations create no new run;
    their output may be archived before retrying the same run.

    Parameters:
        registration_worked (bool): Results were registered, or registration was
            already present. This does not mean comp.isgood=True.
        handle_errors (bool): Allows archiving and same-run retries after failed
            registration. SCF/optimization continuations can be created even
            when this is False.

    Returns:
        str: A report message, which can be '' if no issues are found.
    """

    report = ''
    continuation_stopped = False

    # 1) Handles electronic or optimization failures.
    # 1.1) Tries SCF recovery when electronic convergence failed.
    if comp.status == 'no_scf_convergence':
        new_comp, message = recover_scf(comp, debug=debug)
        report += message
        continuation_stopped = new_comp is None
    # 1.2) Tries optimization recovery where applicable.
    report += recover_optimization(comp, debug=debug)
    # 2) Advances repetitive optimizations and minimum searches.
    report += continue_rep_opt(comp, registration_worked, debug=debug)
    if registration_worked and comp._job.job_setup == 'find_minimum':
        if debug > 0: print('RUN_TASK, step 5.2: Checking minimum-search progress.')
        report += comp._job.continue_minimum_search(comp, debug=debug)
    # 3) Decides whether to retain a failed output or prepare a same-run retry.
    report += handle_failed_output(comp, environment, options, handle_errors=handle_errors, continuation_stopped=continuation_stopped, registration_worked=registration_worked, array_computations=array_computations, debug=debug)
    return report


def handle_failed_output(comp: object, environment: object, options: object, handle_errors: bool=False, continuation_stopped: bool=False, registration_worked: bool=False, *, array_computations: list | None=None, debug: int=0) -> str:
    """Preserves, archives or retries an output whose registration failed.

    - This function is called as a last step when evaluation a potential continuation Computation.
    - Preserves the file if a later run exists or recovery has stopped.
    - With error handling enabled, also preserves queued or running aborted
      attempts unless options.ignore_submitted=True.
    - Otherwise, it moves a nonempty output file to comp.out_path + '_part', or removes an
      empty output, and discards the stored lines and parser object.

    Aborted or empty attempts and finite-difference SCFs without forces can be
    submitted again with the same step and run number. Other failures remain
    pending for a later invocation.

    Parameters:
        handle_errors (bool): Permit file archiving/removal and automatic retry.
        continuation_stopped (bool): Recovery declined another attempt; retain
            the output for inspection.
        registration_worked (bool): Whether the output supplied results for registration.
        array_computations (list | None): Collects same-run retries for a findiff array.

    Returns:
        str: A failure or pending-retry message, or '' if handled/preserved.
    """

    # 1) Checks registration and the forces required for finite differences.
    missing_forces = comp._job.job_setup == 'findiff' and comp.status == 'worked' and getattr(comp,'forces',None) is None
    if debug > 0:
        if missing_forces: print('RUN_TASK, step 5.3: Finite-difference SCF has no usable forces.')
        else:              print(f'RUN_TASK, step 5.3: Registration worked={registration_worked}')
    if registration_worked and not missing_forces: return ''

    # 2) Preserves outputs with a later run or exhausted recovery.
    if comp.has_update:
        if debug > 0: print('    Keeping the superseded output.')
        comp.delete_lines()
        comp.delete_output()
        return ''
    if continuation_stopped: return ''

    # 3) Checks whether automatic error handling is enabled.
    if not handle_errors:
        if missing_forces: return f'{comp.out_path} --> Finite-difference SCF has no usable forces. Rerun with automatic error handling (-e) to retry this attempt.\n'
        return f'Registration failed for current attempt: {comp.out_path} --> Inspect the output or rerun with automatic error handling (-e).\n'

    # 4) Preserves queued or running attempts unless ignore_submitted is set.
    if comp.status == 'aborted' and options.want_submit and array_computations is None:
        comp.check_submission_status(environment, debug=max(debug-1,0))
        if comp.isrunning and not options.ignore_submitted:
            if debug > 0: print('    Already queued or running. Keeping the current output.')
            return ''

    # 5) Removes an empty output or archives a nonempty one with a _part suffix.
    comp.read_lines()
    empty_output = len(comp.output_lines) == 0
    if empty_output:
        if os.path.isfile(comp.out_path): os.remove(comp.out_path)
        if debug > 0: print('    Removed the empty output.')
    else: comp.store(debug=debug)
    # Deletes the stored lines and parser object, so that the next invocation will read the output file again.
    comp.delete_lines()
    comp.delete_output()
    comp.check_files()
    comp._job._workflow._branch._system.should_save = True

    # 6) Resubmits an aborted, empty or force-free attempt under the same run number.
    if comp.status == 'aborted' or empty_output or missing_forces:
        comp.isregistered = False
        comp.isfinished   = False
        comp.isgood       = False
        if missing_forces: comp.qc_data._mod_attr('print_forces',True)
        if not options.want_submit:
            return f'Retry pending for {comp.out_path} --> Automatic submission is disabled.\n'
        if array_computations is not None:
            if debug > 0: print(f'    Adding {comp.inp_name} to the findiff submission list for a same-run retry.')
            array_computations.append(comp)
            return ''
        if not comp.verify_state(comp.qc_data.istate):
            return f"Retry pending for {comp.out_path} --> Initial state '{comp.qc_data.istate}' is missing or lacks geometry.\n"
        if debug > 0: print(f'    Requesting the same run again from State {comp.qc_data.istate!r}.')
        comp.run(environment, options, debug=debug)
        return ''
    return f'Retry pending for {comp.out_path} --> Run SCOPE again to prepare and submit the next attempt.\n'

##############
## Recovery ##
##############
def get_recovery_settings(comp: object, typ: str, debug: int=0) -> tuple[object | None,str,str]:
    """Returns the settings, strategy name and report for a continuation.

    Uses the Job's scf_recovery for electronic convergence failures and
    opt_recovery for geometry continuations. Both default to 'standard'.
    The settings are None when the selected strategy has no further attempt.
    Raises ValueError for unsupported software or recovery types.

    Parameters:
        comp (object): Preceding Computation in the Job.
        typ (str): 'scf', 'opt', 'ts' or 'rep_opt'.
        debug (int): Verbosity passed to the strategy.
    """
    recover = None

    # Selects the routine for the software and the requested continuation.
    if comp.software == 'g16':
        from scope.software.gaussian import g16_recovery

        if typ == 'scf':
            recover = g16_recovery.recover_g16_scf
        elif typ in ['opt','rep_opt'] and comp.type == 'opt':
            recover = g16_recovery.recover_g16_opt
        elif typ == 'ts' and comp.type == 'ts':
            recover = g16_recovery.recover_g16_ts
    elif comp.software == 'qe':
        from scope.software.quantum_espresso import qe_recovery

        if typ == 'scf':
            recover = qe_recovery.recover_qe_scf
        elif typ in ['opt','rep_opt'] and comp.type in ['opt','relax','vc-relax']:
            recover = qe_recovery.recover_qe_opt
    else:
        raise ValueError(f'GET_RECOVERY_SETTINGS: No recovery functions exist for software={comp.software!r}')
    if recover is None:
        raise ValueError(f'GET_RECOVERY_SETTINGS: No {typ!r} recovery function for software={comp.software!r}, computation type={comp.type!r}')

    setting  = 'scf_recovery' if typ == 'scf' else 'opt_recovery'
    strategy = getattr(comp._job.job_data,setting,'standard')
    qc_data, message = recover(comp, recovery=strategy, debug=debug)
    return qc_data, strategy, message


def recover_scf(comp: object, debug: int=0) -> tuple[object | None,str]:
    """Creates or reuses an SCF retry for the supplied Computation.

    Expects the caller to have identified an SCF failure. Delegates QC settings,
    attempt limits, construction and reporting to set_continuation_computation().

    Returns:
        tuple[Computation | None, str]: Continuation Computation and report message
        Continuation is None when no further automatic SCF retry is available.
    """
    new_comp, message = set_continuation_computation(comp, 'scf', debug=debug)
    return new_comp, message

def recover_optimization(comp: object, debug: int=0) -> str:
    """Selects recovery for an unsuccessful optimization or transition-state search.

    Acts only when job.must_be_good=True and the setup is not rep_opt.
    Leaves SCF failures to recover_scf() and aborted attempts to same-run retry.
    opt/relax/vc-relax reuse or create another run;
    Creates/reuses Computations through set_continuation_computation(); files
    are left in place and no submission is made here.

    Returns:
        str: A run-count or failed-TS message, or '' when no report is needed.
    """

    # SCF failures are handled elsewhere
    if comp.status in ['no_scf_convergence','aborted']:
        return ''

    # Rep_opt setups are handled elsewhere
    if comp.isgood or not comp._job.must_be_good or comp._job.job_setup == 'rep_opt':
        return ''

    # Handles optimization-type jobs, including TS searches
    if comp.type in ['opt','relax','vc-relax']:
        _, message = set_continuation_computation(comp, 'opt', debug=debug)
        return message
    elif comp.type == 'ts':
        _, message = set_continuation_computation(comp, 'ts', debug=debug)
        return message
    return ''

##################
## Continuation ##
##################
def continue_rep_opt(comp: object, registration_worked: bool, debug: int=0) -> str:
    """Records a rep_opt attempt's energy and decides whether another step is needed.

    Does nothing for other Job setups beyond 'rep_opt'.
    Stores available energy in job.energies in Hartree, even when this attempt cannot advance.
    Only finished, registered attempts with no later run and status=worked/exhausted/stucked can advance.
    Job.check_convergence() checks the energy, forces and optimization status.
    If not converged, creates the next step unless it exists or max_steps is reached.
    Job.register() invoked later updates the overall Job status.

    Parameters:
        registration_worked (bool): Whether this attempt's registration worked
            or was already available; required before advancing.

    Returns:
        str: A step-limit message, or ''. Does not submit the next step.
    """

    job = comp._job

    # Early exit for other job_setups
    if job.job_setup != 'rep_opt':
        return ''

    # Initializes energy convergence criterion, if it does not exist.
    energy = getattr(comp,'energy',None)
    if energy is not None:
        if comp.step > len(job.energies): job.energies = np.pad(job.energies,(0,comp.step-len(job.energies)))
        job.energies[comp.step-1] = energy
    if not registration_worked or not comp.isfinished or comp.status not in ['worked','exhausted','stucked'] or comp.has_update: return ''
    if debug > 0: print('RUN_TASK, step 5.2: Checking repetitive optimization convergence.')
    if job.check_convergence(comp=comp, debug=debug):
        if debug > 0: print(f'    Repetitive optimization converged at step {comp.step}.')
        return ''
    exists, _ = job.find_computation(keyword=comp.keyword, step=comp.step+1, run_number=1)
    if comp.step < job.job_data.max_steps:
        if not exists:
            _, message = set_continuation_computation(comp, 'rep_opt', debug=debug)
            return message
        if debug > 0: print(f'    Continuing with existing optimization step {comp.step+1}.')
        return ''
    return f'Repetitive optimization exhausted {job.job_data.max_steps} steps without convergence: {comp.out_path} --> Check energy, forces and optimization status.\n'


def set_continuation_computation(comp: object, typ: str, debug: int=0) -> tuple[object | None,str]:
    """Reuses or constructs the Computation following the supplied attempt.

    Parameters:
        comp (object): Preceding Computation, already attached to its Job.
        typ (str): scf/opt/ts keep the step and advance run_number; rep_opt
            advances the step and starts run 1. All retain the keyword.

    Reuses existing continuations without re-evaluating their strategy and
    returns an empty message. For a new attempt, obtains settings from
    get_recovery_settings() and returns the selected strategy's message.

    A new run marks the preceding run has_update=True; a rep_opt step does not.
    New Computations receive origin='<software>_<typ>_recovery_<strategy>'.
    Each strategy has its own attempt count; returning to a previous strategy
    resumes its count. Older origins without a strategy suffix do not count.
    Existing Computations retain their origin when reused or resubmitted.
    New Computations mark Job/Workflow status for registration and the System
    for saving. Input/output files are not generated or moved here, and no job
    is submitted. The Job continuation method is not called.

    Returns:
        tuple[Computation | None,str]: Existing/new successor and an optional
            report message. None indicates that the recovery strategy or
            rep_opt step limit permits no further attempt.
    """
    if typ not in ['scf','opt','ts','rep_opt']: raise ValueError(f'SET_CONTINUATION_COMPUTATION: Unknown type {typ!r}')
    if debug > 0 and typ != 'rep_opt': print(f'RUN_TASK, step 5.1: Checking {typ!r} recovery.')
    job    = comp._job
    system = job._workflow._branch._system

    # 1) Reuses an existing run or step before evaluating new settings.
    if typ == 'rep_opt' and comp.step >= getattr(job.job_data,'max_steps',5):
        return None, ''

    step = comp.step+1 if typ == 'rep_opt' else comp.step
    run  = 1           if typ == 'rep_opt' else comp.run_number+1

    exists, new_comp = job.find_computation(keyword=comp.keyword, step=step, run_number=run)
    if exists:
        if typ != 'rep_opt' and not comp.has_update:
            comp.has_update = True
            system.should_save = True
        if debug > 0: print(f'    Using existing {typ} continuation: step {step}, run {run}.')
        return new_comp, ''

    # 2) Obtains the QC settings, selected strategy and message.
    qc_data, recovery, message = get_recovery_settings(comp, typ, debug=debug)
    if qc_data is None:
        if comp.has_update:
            comp.has_update = False
            system.should_save = True
        return None, message

    # 3) Constructs the Computation and updates hierarchy registration flags.
    new_comp = job.add_computation(qc_data, step, comp.path, comp_keyword=comp.keyword, is_update=typ != 'rep_opt', debug=max(debug-1,0))
    new_comp.origin = f'{comp.software}_{typ}_recovery_{recovery}'
    new_comp.set_name()
    new_comp.set_paths()
    if typ != 'rep_opt': comp.has_update = True
    job.isregistered = False
    job._workflow.isregistered = False
    system.should_save = True
    if debug > 0:
        if typ == 'rep_opt': print(f'    Created optimization step {step}, run {run} from State {qc_data.istate!r}.')
        else: print(f'    Created {typ} continuation: step {step}, run {run} from State {qc_data.istate!r} (strategy={recovery!r}).')
    return new_comp, message


###################
# Preflight checks #
###################
def get_status(sys_folder: str, branch_name: str, debug: int=0):
    ##########################################################
    ## Function to determine whether the computations of    ##
    ## a Branch for a given system have already finished    ##
    ## without having to load the system file, to save time ##
    ##########################################################

    ## If system file does not exist
    if not os.path.isdir(f"{sys_folder}"):
        print(f"RUN_TASK.GET_STATUS: System path {sys_folder} does not exist")
        return "absent"

    ## Otherwise.. it looks for files with standardized names (see setup functions in scope.classes_workflow)
    branch_name = branch_name.lower().replace(' ','_')
    if os.path.isfile(os.path.join(sys_folder,'TERMINATED')) or os.path.isfile(os.path.join(sys_folder,f'{branch_name}_TERMINATED')): return "terminated"
    if os.path.isfile(os.path.join(sys_folder,f'{branch_name}_FINISHED')): return "finished"
    return "active"

######
def verify_files(sys_path: str, global_env: str | object, inp_paths: list, debug=0) -> bool:
    sys_file  = os.path.isfile(sys_path)
    inp_files = all(os.path.isfile(ip) for ip in inp_paths)
    if isinstance(global_env, str):      env_file = os.path.isfile(global_env)
    elif isinstance(global_env, object): env_file = os.path.isfile(global_env.filepath)
    if sys_file and inp_files and env_file: return True
    else:
        if debug > 0:
            if not sys_file: print(f"RUN_TASK.VERIFY_FILES: System file {sys_path} does not exist")
            if not inp_files:
                for ip in inp_paths:
                    if not os.path.isfile(ip): print(f"RUN_TASK.VERIFY_FILES: Job file {ip} does not exist")
            if not env_file:
                if isinstance(global_env, str):      print(f"RUN_TASK.VERIFY_FILES: Environment file {global_env} does not exist")
                elif isinstance(global_env, object): print(f"RUN_TASK.VERIFY_FILES: Environment file {global_env.filepath} does not exist")
    return False

######
def verify_paths(global_env: object, sys: object, debug: int=0) -> bool:
    ## Check Env Paths
    if global_env.check_paths(debug=debug):
        if debug > 0: print(f"RUN_TASK.VERIFY_PATHS: Environment Paths were Located")
    else:
        raise    ValueError(f"RUN_TASK.VERIFY_PATHS: Environment Paths were NOT Located. Please check paths in environment at {global_env.filepath}")

    ## Check Sys Paths
    if sys.check_paths(debug=debug):
        if debug > 0: print(f"RUN_TASK.VERIFY_PATHS: System Paths were Located")
    else:
        if debug > 0: print(f"RUN_TASK.VERIFY_PATHS: System Paths were NOT Located. Resetting from Environment")
        update = sys.set_paths_from_environment(global_env, debug=debug)  ## Checks and resets paths if necessary
        if not update: raise ValueError(f"RUN_TASK.VERIFY_PATHS: System Paths could not be RESET. Please check paths in system at {sys.sys_file}")
        else: print(f"RUN_TASK.VERIFY_PATHS: system paths reset")
    return True

######
def verify_status(sys_path: str, inp_paths: list, debug: int=0) -> bool:
    """Checks each requested branch once and returns True if any is active."""

    sys_folder = os.path.dirname(sys_path)
    if debug > 0: print(f"RUN_TASK.VERIFY_STATUS: searching status files in {sys_folder}")
    if debug > 0: print(f"RUN_TASK.VERIFY_STATUS: found {os.listdir(sys_folder)} files in folder")

    ## Collects the distinct branch names in task order
    branch_names = []
    for inp_path in inp_paths:
        job_data = set_job_data(inp_path, section="&job_data", debug=0)
        branch_names.append(job_data.branch.lower().replace(' ','_'))
    branch_names = list(dict.fromkeys(branch_names))
    if debug > 0: print(f"RUN_TASK.VERIFY_STATUS: found {branch_names=}")

    ## Checks Status of all branches
    all_status = []
    for br in branch_names:
        all_status.append(get_status(sys_folder, br, debug=debug))
    if debug > 0: print(f"RUN_TASK.VERIFY_STATUS: found {all_status=}")

    ## If any is active, then proceed (i.e. whether the system must be loaded) is true
    if any(s == 'active' for s in all_status): proceed = True
    else:                                      proceed = False

    ## Apart from that, informs if any other status is found
    if debug > 0:
        if any(all_status) == 'terminated':
            tidx = [i for i, status in enumerate(all_status) if status == 'terminated']
            for t in tidx:
                print(f"RUN_TASK.VERIFY_STATUS: Branch {branch_names[t]} is TERMINATED. Job will be skipped.")
                print(f"RUN_TASK.VERIFY_STATUS: If you wish to activate it, remove file 'TERMINATED' in {sys_folder}/{branch_names[t]}")
        if any(all_status) == 'finished':
            tidx = [i for i, status in enumerate(all_status) if status == 'finished']
            for t in tidx:
                print(f"RUN_TASK.VERIFY_STATUS: Branch {branch_names[t]} is FINISHED. Job will be skipped.")
                print(f"RUN_TASK.VERIFY_STATUS: If you wish to activate it, remove file '{branch_names[t]}_FINISHED' in {sys_folder}/{branch_names[t]}")
    if debug > 0: print(f"RUN_TASK.VERIFY_STATUS: returning {proceed=}")

    return proceed


run_task_v2 = run_task
