import numpy as np


def input_data(problem=1):
    """
    Defines input parameters for the Axisymmetric Steady-State Viscoelastodynamic
    Boundary Element Method (BEM) simulation (`AXIDIN`) in cylindrical meridian
    coordinates (r, z) using constant boundary elements (`line`).

    Reference:
        Carrion, R. (2000). "Sintese de Concentrador Acustico atraves de uma
        Formulacao Axi-simetrica do Metodo dos Elementos de Contorno".
        M.Sc. Dissertation, UNICAMP, Chapter 4.

    Available problems:
        1 : Fixed-Fixed Solid Cylinder under Harmonic Axial Band Traction
            (Section 4.2.2, `barra.geo` / `barra.msh`, `EBFF64F1.DAT` + `EBFF64F2.DAT`)
        2 : Fixed-Free Solid Cylinder under Harmonic End Axial Traction
            (Section 4.2.1, `barra.geo` / `barra.msh`)

    Boundary condition types in `bound_cond`:
        * type_r, type_z = 0 : Prescribed displacement in radial (r) or axial (z) direction
        * type_r, type_z = 1 : Prescribed traction in radial (r) or axial (z) direction
    """
    selected_problem = problem

    if selected_problem == 1:
        # Problem 1: Fixed-Fixed Bar (Section 4.2.2 of Carrion, 2000)
        # Meridian domain: r in [0.0, 0.6] m, z in [0.0, 12.0] m (L / 2R = 10:1)
        # Bottom (z = 0)        : fixed (u_r = 0, u_z = 0)
        # Outer free (r = 0.6)  : traction-free (t_r = 0, t_z = 0)
        # Outer loaded (r = 0.6): harmonic axial shear traction t_z = 1.0 on z in [0.50, 0.75] m
        # Top (z = 12.0)        : fixed (u_r = 0, u_z = 0)
        bound_cond = {
            'bottom':       {'type_r': 0, 'value_r': 0.0, 'type_z': 0, 'value_z': 0.0},
            'outer_free':   {'type_r': 1, 'value_r': 0.0, 'type_z': 1, 'value_z': 0.0},
            'outer_loaded': {'type_r': 1, 'value_r': 0.0, 'type_z': 1, 'value_z': 1.0},
            'top':          {'type_r': 0, 'value_r': 0.0, 'type_z': 0, 'value_z': 0.0},
        }
        E = 2.6
        nu = 0.3
        rho = 1.0
        damp = 0.0
        ngauss = 4
        file_name = 'barra'
        title = 'EX AXISIMETRICO DINAMICO BARRA FIXA-FIXA (64 EL. CTES.)'
        problem_type = 'fixed_fixed_bar'

        # Frequency sweep parameters: 129 steps in [0.01, 1.41] rad/s
        freq_start = 0.01
        freq_end = 1.41
        n_freq = 129
        frequencies = np.linspace(freq_start, freq_end, n_freq)

        # Fundamental analytical frequency w_1 = pi * sqrt(E/rho) / L = 0.4221 rad/s
        # (Normalized by w_ref = 0.42 rad/s in Carrion's dissertation and FINAL.FOR)
        vc = np.sqrt(E / rho)
        L_bar = 12.0
        R_bar = 0.6
        w_ref = 0.42
        dof_mon = 100  # Element 50 axial displacement u_z at (r=0.6, z=10.375 m)
        internal_points = [(0.0, 10.5)]

        analytical_params = {
            'R': R_bar,
            'L': L_bar,
            'nr': 7,
            'nz': 50,
            'vc': vc,
            'w_ref': w_ref,
            'bc_type': 'fixed-fixed',
            'modes': [1, 2, 3],
            'w_analytical': [n * np.pi * vc / L_bar for n in (1, 2, 3)],
            'w_norm_modes': [1.0, 2.0, 3.0],
            'monitored_point': (0.6, 10.375),
        }

    elif selected_problem == 2:
        # Problem 2: Fixed-Free Bar (Section 4.2.1 of Carrion, 2000)
        # Bottom (z = 0)  : fixed (u_r = 0, u_z = 0)
        # Outer (r = 0.6) : traction-free (t_r = 0, t_z = 0)
        # Top (z = 12.0)  : uniform harmonic axial traction (t_r = 0, t_z = 1.0)
        bound_cond = {
            'bottom':       {'type_r': 0, 'value_r': 0.0, 'type_z': 0, 'value_z': 0.0},
            'outer_free':   {'type_r': 1, 'value_r': 0.0, 'type_z': 1, 'value_z': 0.0},
            'outer_loaded': {'type_r': 1, 'value_r': 0.0, 'type_z': 1, 'value_z': 0.0},
            'top':          {'type_r': 1, 'value_r': 0.0, 'type_z': 1, 'value_z': 1.0},
        }
        E = 2.6
        nu = 0.3
        rho = 1.0
        damp = 0.0
        ngauss = 4
        file_name = 'barra'
        title = 'EX AXISIMETRICO DINAMICO BARRA FIXA-LIVRE (64 EL. CTES.)'
        problem_type = 'fixed_free_bar'

        # Frequency sweep parameters: 129 steps in [0.01, 1.11] rad/s
        freq_start = 0.01
        freq_end = 1.11
        n_freq = 129
        frequencies = np.linspace(freq_start, freq_end, n_freq)

        # Fundamental analytical frequency w_1 = pi * sqrt(E/rho) / (2*L) = 0.2111 rad/s
        vc = np.sqrt(E / rho)
        L_bar = 12.0
        R_bar = 0.6
        w_ref = 0.21
        dof_mon = 128  # Element 64 axial displacement u_z at (r=0.05, z=12.0 m)
        internal_points = [(0.0, 10.5)]

        analytical_params = {
            'R': R_bar,
            'L': L_bar,
            'nr': 7,
            'nz': 50,
            'vc': vc,
            'w_ref': w_ref,
            'bc_type': 'fixed-free',
            'modes': [1, 3, 5],
            'w_analytical': [n * np.pi * vc / (2.0 * L_bar) for n in (1, 3, 5)],
            'w_norm_modes': [1.0, 3.0, 5.0],
            'monitored_point': (0.05, 12.0),
        }

    else:
        raise ValueError(f"Unknown problem selection: {selected_problem}. Choose 1 or 2.")

    return {
        'problem': selected_problem,
        'problem_type': problem_type,
        'title': title,
        'bound_cond': bound_cond,
        'E': E,
        'nu': nu,
        'rho': rho,
        'damp': damp,
        'ngauss': ngauss,
        'file_name': file_name,
        'freq_start': freq_start,
        'freq_end': freq_end,
        'n_freq': n_freq,
        'frequencies': frequencies,
        'w_ref': w_ref,
        'dof_mon': dof_mon,
        'internal_points': internal_points,
        'analytical_params': analytical_params,
    }
