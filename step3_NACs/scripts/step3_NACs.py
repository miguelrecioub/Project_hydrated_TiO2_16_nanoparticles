import os, time, copy, sys
import numpy as np
import scipy.sparse as sp

from libra_py import units
from libra_py import data_conv
import libra_py.packages.cp2k.methods as CP2K_methods
import libra_py.citools.ci as ci
import libra_py.orthogonalizations as ortho
from liblibra_core import *

class tmp:
    pass

def cp2k_compute_adi(q, params, full_id):
    """
    Compute adiabatic electronic properties and derivative couplings
    for a single trajectory using CP2K TDDFPT outputs and CI overlap analysis.

    This function performs a single electronic structure evaluation step in a
    trajectory-based nonadiabatic dynamics simulation. It constructs adiabatic
    and vibronic Hamiltonians, evaluates time-overlap matrices between electronic
    states at consecutive time steps, and estimates derivative couplings using
    finite-difference time overlaps.

    The implementation assumes that CP2K TDDFPT calculations have already been
    executed externally and that all required output files (log files and MO
    overlap matrices) are available.

    Parameters
    ----------
    q : MATRIX
        Nuclear coordinates for all trajectories.
        Shape: (3*N_atoms, N_trajectories)
        Units: Bohr

    params : dict
        Dictionary containing simulation parameters and trajectory-specific data.

        Required keys
        -------------
        nstates : int
            Number of adiabatic electronic states.

        logfile_name : str
            Path to CP2K TDDFPT log file.

        time_overlap_filename : str
            Path to sparse MO overlap matrix file (.npz format).

        atom_labels : list of str
            Atomic symbols (currently not used directly in this function).

        lowest_orbital : int
            Lowest orbital index included in the overlap matrix (1-based indexing).

        Optional keys
        -------------
        dt : float, default=41.0
            Nuclear time step (atomic units).

        ci_threshold : float, default=1e-3
            Threshold for CI coefficient truncation.

        nelec_act_space : int, optional
            Number of electrons in the active space. If not provided,
            the full orbital space is used.

        working_directory_prefix : str, default="wd"
            Prefix for trajectory-specific working directories.

        Internal state (updated in-place)
        --------------------------------
        data_prev : dict
            Previous CI/electronic structure data per trajectory.

        coordinates_prev : dict
            Previous nuclear coordinates per trajectory.

        is_first_time : dict
            Flags indicating first step per trajectory.

        act_state : dict
            Active electronic state per trajectory (currently only used in commented sections).

    full_id : int or object
        Encoded trajectory identifier. The last element corresponds to `itraj`.

    Returns
    -------
    obj : tmp
        Container object with computed electronic properties.

        Attributes
        ----------
        ham_adi : CMATRIX (nstates, nstates)
            Adiabatic Hamiltonian (diagonal energies).

        hvib_adi : CMATRIX (nstates, nstates)
            Vibronic Hamiltonian including derivative coupling terms:
                H_ij = E_i δ_ij - i d_ij

        time_overlap_adi : CMATRIX (nstates, nstates)
            Time-overlap matrix:
                S_ij = <Ψ_i(t) | Ψ_j(t + dt)>

        basis_transform : CMATRIX (nstates, nstates)
            Basis transformation matrix (identity).

        nac_adi : CMATRIX (nstates, nstates)
            Placeholder for nonadiabatic couplings (currently unused).

        d1ham_adi : CMATRIXList (length = ndof)
            Derivatives of Hamiltonian w.r.t. nuclear coordinates
            (currently zero-filled; forces code is commented out).

        dc1_adi : CMATRIXList (length = ndof)
            Derivative couplings per nuclear degree of freedom
            (currently zero-filled unless NACV block is enabled).

    Notes
    -----
    - Ground state energy is set to zero; excited-state energies are averaged
      between previous and current time steps.

    - Time-overlaps are computed at the CI level using molecular orbital overlaps
      and CI coefficients from consecutive steps.

    - Derivative couplings are approximated via:
          d_ij = (S_ij - S_ji) / (2 * dt)

      and included in the vibronic Hamiltonian as:
          H_ij = -i * d_ij  (off-diagonal terms)

    - Active space selection:
        * If `nelec_act_space` is None → full orbital space is used.
        * Otherwise, a truncated space around HOMO is constructed.

    - The function assumes:
        * Closed-shell (restricted) calculations (`isUKS=False`)
        * Real-valued CI overlaps

    - NACVs (analytic derivative couplings) and forces are currently disabled
      but can be enabled via the commented sections.

    - All trajectory-specific data is stored in `params` to support
      multi-trajectory simulations.

    Limitations
    -----------
    - No phase correction is applied to CI states.
    - Overlap matrix is assumed to be correctly aligned (no orbital reordering).
    - No error handling for missing files (e.g., overlap matrix).
    - Vibronic Hamiltonian neglects diagonal derivative terms.

    Example
    -------
    >>> obj = cp2k_compute_adi(q, params, full_id)
    >>> print(obj.ham_adi)
    >>> print(obj.time_overlap_adi)
    >>> print(obj.hvib_adi)
    """

    # ================= Decode trajectory index =================
    Id = Cpp2Py(full_id)
    itraj = Id[-1]

    # ================= Extract coordinates =================
    coords = q.col(itraj)
    coordinates = data_conv.MATRIX2nparray(coords, float)

    ndof = coords.num_of_rows
    nat = ndof // 3

    # ================= Safe param access =================
    params.setdefault("MO_prev", {})
    params.setdefault("data_prev", {})
    params.setdefault("coordinates_prev", {})
    params.setdefault("s_ci_inv_prev", {})
    params.setdefault("is_first_time", {})
    params.setdefault("act_state", {})

    is_first_time = params["is_first_time"].get(itraj, True)
    act_state = params["act_state"].get(itraj, 0)
    nelec_act_space = params.get("nelec_act_space", None)

    lowest_orbital = params["lowest_orbital"]

    # ================= Read parameters =================
    dt = float(params.get("dt", 41.0))
    atom_labels = params["atom_labels"]

    wd_prefix = params.get("working_directory_prefix", "wd")
    wd = f"{wd_prefix}_itraj{itraj}"

    # ================= Run CP2K =================
    # Currently - we just take the external files

    # ================= Previous coordinates =================
    if is_first_time:
        coordinates_prev = coordinates.copy()
    else:
        coordinates_prev = params["coordinates_prev"].get(itraj, coordinates).copy()

    # ================= Read electronic structure =================
    nstates = params["nstates"]

    read_params = {
        "number_of_states": nstates,
        "logfile_name": params["logfile_name"],
        "ci_threshold": params.get("ci_threshold", 0.001),
        'isUKS': False
    }
    info, data_curr = CP2K_methods.read_cp2k_tddfpt_log_file(read_params)
    #print(F"info = {info}")


    # ================= Previous electronic data =================
    if is_first_time:
        data_prev = copy.deepcopy(data_curr)
    else:
        data_prev = params["data_prev"].get(itraj, data_curr)

    # ================= Build object =================
    obj = tmp()
    obj.ham_adi = CMATRIX(nstates, nstates)
    obj.nac_adi = CMATRIX(nstates, nstates)
    obj.hvib_adi = CMATRIX(nstates, nstates)
    obj.basis_transform = CMATRIX(nstates, nstates)
    obj.time_overlap_adi = CMATRIX(nstates, nstates)
    obj.overlap_adi = CMATRIX(nstates, nstates)

    # ================= Compute overlaps =================

    st_mo = sp.load_npz(params["time_overlap_filename"]).todense()
    s_mo = sp.load_npz(params["overlap_filename"]).todense()

    ndim = st_mo.shape[0] // 2
    print(F"ndim = {ndim}")
    orbital_space = list(range(lowest_orbital, lowest_orbital + ndim  ))

    #================= Construct active space ==================
    active_space = None
    if nelec_act_space is None:
        active_space = list(orbital_space)
    else:
        min_indx = info["nocc"] - nelec_act_space//2 + 1
        if min_indx > info["min_occ"]:
            min_elec = ((info["nocc"] - info["min_occ"]) + 1 )*2
            raise ValueError(f"The `nelec_act_space` should be at least { min_elec }")
        active_space = list(range(min_indx, info["max_vir"]+1))

    #================= Compute CI time-overlaps =============
    # lowest_orbital = homo_indx - nocc => nocc = homo_indx - lowest_orbital
    # highest_orbital = homo_indx + nvirt => nvirt = highest_orbital - homo_indx
    # The actual number of electrons is determined by the active_space if
    # it is not None!
    highest_orbital = lowest_orbital + ndim - 1
    ovlp_params = {"homo_indx":info["nocc"],
                   "nocc":info["nocc"] - lowest_orbital,
                   "nvirt": highest_orbital - info["nocc"],
                   "nelec": (info["nocc"] - lowest_orbital + 1) * 2,
                   "nstates":nstates,
                   "active_space":active_space,
                   "orbital_space": orbital_space
                   }

    #print(F"orbital_space of the overlap matrix (the 1-based indices of orbitals): {orbital_space}")
    #print("active_space = ", active_space)

    st_ci = ci.overlap(st_mo, data_prev, data_curr, ovlp_params)
    s_ci = ci.overlap(s_mo, data_curr, data_curr, ovlp_params)

    s_ci_inv_curr = ortho.lowdin_inverse_sqrt(s_ci)
    s_ci_inv_prev = None
    if is_first_time:
        s_ci_inv_prev = copy.deepcopy(s_ci_inv_curr)
    else:
        s_ci_inv_prev = params["s_ci_inv_prev"].get(itraj, s_ci_inv_curr)

    s_ci = s_ci_inv_curr @ s_ci @ s_ci_inv_curr
    st_ci = s_ci_inv_prev @ st_ci @ s_ci_inv_curr


    # ================= Populate Hamiltonian =================
    for i in range(nstates):
        energy = 0.0 if i == 0 else 0.5 * (
            data_prev[0][i - 1] + data_curr[0][i - 1]
        )

        obj.ham_adi.set(i, i, energy)
        obj.hvib_adi.set(i, i, energy)
        obj.basis_transform.set(i, i, 1.0)

        for j in range(nstates):
            obj.time_overlap_adi.set(i, j, float(st_ci[i, j]))
            obj.overlap_adi.set(i,  j, float(s_ci[i,j]) )

    # ================== Forces ===============================
    obj.d1ham_adi = CMATRIXList()
    for idof in range(ndof):
        obj.d1ham_adi.append(CMATRIX(nstates, nstates))

    #for iatom in range(nat):
    #    obj.d1ham_adi[3 * iatom + 0].set(act_state, act_state, -forces[0, iatom] * (1.0 + 0.0j))
    #    obj.d1ham_adi[3 * iatom + 1].set(act_state, act_state, -forces[1, iatom] * (1.0 + 0.0j))
    #    obj.d1ham_adi[3 * iatom + 2].set(act_state, act_state, -forces[2, iatom] * (1.0 + 0.0j))

    # ================= Derivative couplings ====================
    obj.dc1_adi = CMATRIXList()
    for idof in range(ndof):
        obj.dc1_adi.append(CMATRIX(nstates, nstates))

    #if os.path.exists(f"{wd}/NACV.DAT"):
    #    nacv = read_nacv(f"{wd}/NACV.DAT")
    #    for iatom in range(nat):
    #        for i in range(nstates):
    #            for j in range(nstates):
    #                obj.dc1_adi[3 * iatom + 0].set(i, j, nacv[i,j,0,iatom] * (1.0 + 0.0j))
    #                obj.dc1_adi[3 * iatom + 1].set(i, j, nacv[i,j,1,iatom] * (1.0 + 0.0j))
    #                obj.dc1_adi[3 * iatom + 2].set(i, j, nacv[i,j,2,iatom] * (1.0 + 0.0j))

    # ================= Compute derivative couplings =================
    for i in range(nstates):
        for j in range(i + 1, nstates):
            dij = ( obj.time_overlap_adi.get(i, j) - obj.time_overlap_adi.get(j, i) ) / (2.0 * dt)
            obj.hvib_adi.set(i, j, -1j * dij)
            obj.hvib_adi.set(j, i, +1j * dij)

    # ================= Store state =================
    #params["MO_prev"][itraj] = MO_curr.copy()
    params["data_prev"][itraj] = copy.deepcopy(data_curr)
    params["s_ci_inv_prev"][itraj] = copy.deepcopy(s_ci_inv_curr)
    params["coordinates_prev"][itraj] = coordinates.copy()
    params["is_first_time"][itraj] = False

    return obj

labels, q = CP2K_methods.read_trajectory_xyz_file("../../dynamics_1600_100K.xyz", 0)
print(labels)
print(q)

params = {"atom_labels":labels, "timestep":0,
          "dt":1.0*units.fs2au,
          "ci_threshold":0.005,
          "lowest_orbital": 92,
          "nstates": 11,
          "nelec_act_space":None,
          "is_first_time":{0:True},
          "act_state":{0:1},
         }
print(params)

# Emulates 1 trajectory
full_id = Py2Cpp_int([0, 0])

res = "wholeresults_4"
# Create working directory, if doesn't exist
if not os.path.exists(res):
    os.mkdir(res)

# Do the first 5 steps
for i in range(100):
    print(F"======== Iteration {i} ==============")
    labels, q = CP2K_methods.read_trajectory_xyz_file("../../dynamics_1600_100K.xyz", i)
    params["timestep"] = i
    params["logfile_name"] = F"../../all_logfiles/step_{100+i}.log"
    params["time_overlap_filename"] = F"../../res/St_ks_{100+i}.npz"
    params["overlap_filename"] = F"../../res/S_ks_{100+i}.npz"

    obj = cp2k_compute_adi(q, params, full_id)
    obj.ham_adi.show_matrix(F"{res}/ham_adi_{i}.txt")
    obj.hvib_adi.show_matrix(F"{res}/hvib_adi_{i}.txt")
    obj.time_overlap_adi.real().show_matrix(F"{res}/st_adi_{i}.txt")
    obj.overlap_adi.real().show_matrix(F"{res}/s_adi_{i}.txt")
