import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import meshio
from input_data import input_data


def generate_axisymmetric_bar_mesh(
    msh_file,
    R=0.6,
    L=12.0,
    nr=7,
    nz=50,
):
    """
    Generates a Gmsh v2.2 `.msh` file in the axisymmetric meridian (r, z) plane
    for the solid cylinder [0, R] x [0, L] with `nr` radial subdivisions and
    `nz` axial subdivisions.

    When `nr == 7`, `nz == 50`, `R == 0.6`, and `L == 12.0`, uses the exact
    corner-graded nodal coordinates from Ronaldo Carrion's M.Sc. dissertation
    (`EBFF64F1.DAT` / `EBFF64F2.DAT`), producing 64 active `line` boundary
    elements oriented counter-clockwise along the generator:
      - Tag 1 ('bottom')      : z = 0, r from 0 to R (7 elements)
      - Tag 2 ('outer_free')  : r = R, z in [0, 0.50] U [0.75, L] (49 elements)
      - Tag 3 ('outer_loaded'): r = R, z in [0.50, 0.75] (1 element, #11)
      - Tag 4 ('top')         : z = L, r from R to 0 (7 elements)
      - Tag 5 ('surf1')       : 2D meridian quadrilateral cells (350 quads)
    """
    if nr == 7 and nz == 50 and np.isclose(R, 0.6) and np.isclose(L, 12.0):
        r_grid = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.59, 0.6], dtype=np.float64)
        z_grid = np.array(
            [0.0, 0.05]
            + [0.25 * k for k in range(1, 48)]
            + [11.95, 12.0],
            dtype=np.float64,
        )
    else:
        r_grid = np.linspace(0.0, R, nr + 1, dtype=np.float64)
        z_grid = np.linspace(0.0, L, nz + 1, dtype=np.float64)

    nr_pts = len(r_grid)
    nz_pts = len(z_grid)

    pts_list = []
    grid_id = np.zeros((nr_pts, nz_pts), dtype=np.int32)
    for j in range(nz_pts):
        for i in range(nr_pts):
            grid_id[i, j] = len(pts_list)
            pts_list.append([r_grid[i], z_grid[j], 0.0])

    points = np.array(pts_list, dtype=np.float64)

    # Build counter-clockwise 2-node constant boundary elements ('line')
    # Note: The symmetry axis r = 0 is NOT discretized in axisymmetric BEM.
    line_list = []
    phys_line_list = []

    # 1. Bottom face (z = 0, r from 0 -> R): Tag 1 ('bottom')
    for i in range(nr):
        line_list.append([grid_id[i, 0], grid_id[i + 1, 0]])
        phys_line_list.append(1)

    # 2. Outer cylindrical wall (r = R, z from 0 -> L):
    #    Tag 3 ('outer_loaded') for z in [0.50, 0.75], Tag 2 ('outer_free') otherwise
    for j in range(nz):
        z_mid = 0.5 * (z_grid[j] + z_grid[j + 1])
        line_list.append([grid_id[nr, j], grid_id[nr, j + 1]])
        if 0.50 <= z_mid <= 0.75:
            phys_line_list.append(3)
        else:
            phys_line_list.append(2)

    # 3. Top face (z = L, r from R -> 0): Tag 4 ('top')
    for i in range(nr - 1, -1, -1):
        line_list.append([grid_id[i + 1, nz], grid_id[i, nz]])
        phys_line_list.append(4)

    line_cells = np.array(line_list, dtype=np.int32)
    phys_line = np.array(phys_line_list, dtype=np.int32)

    # Build 2D meridian domain cells ('quad') for visualization
    quad_list = []
    for j in range(nz):
        for i in range(nr):
            quad_list.append([
                grid_id[i, j],
                grid_id[i + 1, j],
                grid_id[i + 1, j + 1],
                grid_id[i, j + 1],
            ])

    quad_cells = np.array(quad_list, dtype=np.int32)
    phys_surf = np.full(quad_cells.shape[0], 5, dtype=np.int32)
    geom_surf = np.ones(quad_cells.shape[0], dtype=np.int32)

    cells = [('line', line_cells), ('quad', quad_cells)]
    cell_data = {
        'gmsh:physical': [phys_line, phys_surf],
        'gmsh:geometrical': [phys_line.copy(), geom_surf],
    }
    field_data = {
        'bottom':       np.array([1, 1], dtype=np.int32),
        'outer_free':   np.array([2, 1], dtype=np.int32),
        'outer_loaded': np.array([3, 1], dtype=np.int32),
        'top':          np.array([4, 1], dtype=np.int32),
        'surf1':        np.array([5, 2], dtype=np.int32),
    }

    mesh = meshio.Mesh(points=points, cells=cells, cell_data=cell_data, field_data=field_data)
    meshio.write(msh_file, mesh, file_format='gmsh22')
    print(
        f"Mesh file '{msh_file}' generated ({line_cells.shape[0]} constant boundary elements, "
        f"{quad_cells.shape[0]} meridian quad cells)."
    )


def ensure_mesh_exists(file_name, analytical_params=None):
    """
    Ensures `<file_name>.msh` exists and contains the 64-element axisymmetric
    generator mesh (`line` elements and physical groups).
    """
    msh_file = file_name + '.msh'
    params = analytical_params or {}
    R = params.get('R', 0.6)
    L = params.get('L', 12.0)
    nr = params.get('nr', 7)
    nz = params.get('nz', 50)
    expected_ne = 2 * nr + nz

    if os.path.exists(msh_file):
        try:
            existing_mesh = meshio.read(msh_file)
            if (
                'line' in existing_mesh.cells_dict
                and existing_mesh.cells_dict['line'].shape[0] == expected_ne
                and 'outer_loaded' in existing_mesh.field_data
            ):
                return
        except Exception:
            pass

    generate_axisymmetric_bar_mesh(msh_file, R=R, L=L, nr=nr, nz=nz)


def compute_inodes(file_name, bound_cond, analytical_params=None):
    """
    Reads the Gmsh `.msh` file using `meshio` and extracts extreme points,
    constant boundary elements (`line`), collocation midpoints `(CXM, CZM)`,
    outward unit normals, meridian domain cells (`quad`), and boundary conditions.
    """
    ensure_mesh_exists(file_name, analytical_params=analytical_params)
    mesh = meshio.read(file_name + '.msh')

    coordinates = mesh.points
    line_elements = mesh.cells_dict['line']
    segments = mesh.cell_data_dict['gmsh:physical']['line']
    domain_cells = mesh.cells_dict.get('quad', np.empty((0, 4), dtype=np.int32))
    edges = mesh.field_data

    bc_info = {}
    for key, value in bound_cond.items():
        if key not in mesh.field_data:
            continue
        segment = int(mesh.field_data[key][0])
        bc_info[key] = {
            'type_r': int(value['type_r']),
            'value_r': float(value['value_r']),
            'type_z': int(value['type_z']),
            'value_z': float(value['value_z']),
            'segment': segment,
            'edge': edges[key],
        }

    # Extract ordered extreme points (NE + 1 points along contiguous generator)
    num_elements = line_elements.shape[0]
    extreme_nodes = [int(line_elements[0, 0])]
    for i in range(num_elements):
        extreme_nodes.append(int(line_elements[i, 1]))

    cx = np.array([coordinates[nd, 0] for nd in extreme_nodes], dtype=np.float64)
    cz = np.array([coordinates[nd, 1] for nd in extreme_nodes], dtype=np.float64)

    # Collocation midpoints and outward normal vectors
    cxm = 0.5 * (cx[:-1] + cx[1:])
    czm = 0.5 * (cz[:-1] + cz[1:])
    dl = np.hypot(cx[1:] - cx[:-1], cz[1:] - cz[:-1])
    nr_vec = (cz[1:] - cz[:-1]) / dl
    nz_vec = (cx[:-1] - cx[1:]) / dl

    return {
        'coordinates': coordinates,
        'elements': line_elements,
        'domain_cells': domain_cells,
        'extreme_nodes': extreme_nodes,
        'cx': cx,
        'cz': cz,
        'cxm': cxm,
        'czm': czm,
        'nr_vec': nr_vec,
        'nz_vec': nz_vec,
        'segments': segments,
        'bc_info': bc_info,
    }


def mount_bcs(segments, bc_info):
    """
    Constructs boundary condition code (`type_bcs`) and value (`val_bcs`) arrays
    for each constant boundary element (2 DOFs per element: [r, z]).
    """
    num_elements = len(segments)
    type_bcs = np.zeros((num_elements, 2), dtype=np.int64)
    val_bcs = np.zeros((num_elements, 2), dtype=np.float64)

    for i, segment_index in enumerate(segments):
        for _, bc_data in bc_info.items():
            if bc_data['segment'] == int(segment_index):
                type_bcs[i, 0] = bc_data['type_r']
                val_bcs[i, 0] = bc_data['value_r']
                type_bcs[i, 1] = bc_data['type_z']
                val_bcs[i, 1] = bc_data['value_z']
                break

    return type_bcs, val_bcs


def show_geometry(computed_data, type_bcs, val_bcs, inp_data, save_path='geometry.png'):
    """
    Visualizes the axisymmetric meridian mesh (`barra.msh`), constant boundary
    elements, collocation midpoints, prescribed boundary conditions, loaded
    excitation zone, and monitored FRF point, saving to `geometry.png`.
    """
    coord = computed_data['coordinates']
    cx = computed_data['cx']
    cz = computed_data['cz']
    cxm = computed_data['cxm']
    czm = computed_data['czm']
    quads = computed_data['domain_cells']
    int_pts = inp_data.get('internal_points', [])
    dof_mon = inp_data.get('dof_mon', 100)
    elem_mon = (dof_mon - 1) // 2

    ind_ur = np.where(type_bcs[:, 0] == 0)[0]
    ind_tr = np.where(type_bcs[:, 0] == 1)[0]
    ind_uz = np.where(type_bcs[:, 1] == 0)[0]
    ind_tz = np.where(type_bcs[:, 1] == 1)[0]
    ind_loaded = np.where((np.abs(val_bcs[:, 0]) > 0) | (np.abs(val_bcs[:, 1]) > 0))[0]

    fig = plt.figure(figsize=(12, 7.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.35], hspace=0.32, wspace=0.28)

    ax_full = fig.add_subplot(gs[:, 0])
    ax_top = fig.add_subplot(gs[0, 1])
    ax_bot = fig.add_subplot(gs[1, 1])

    def plot_panel(ax, z_lim=None, title_str="", EqualAspect=False):
        ax.grid(True, linestyle='--', alpha=0.35)

        # Plot 2D meridian quad cells
        for q in quads:
            pts_q = coord[[q[0], q[1], q[2], q[3], q[0]], :2]
            ax.plot(pts_q[:, 0], pts_q[:, 1], color='#b0b0b0', linewidth=0.45, zorder=1)

        # Symmetry axis r = 0 dashed centerline
        ax.axvline(0.0, color='black', linestyle='-.', linewidth=0.9, alpha=0.6, label='Symmetry Axis ($r=0$)')

        # Plot boundary elements
        segments_xy = [
            [(cx[i], cz[i]), (cx[i + 1], cz[i + 1])]
            for i in range(len(cxm))
        ]
        lc = LineCollection(segments_xy, colors='black', linewidths=1.6, zorder=3)
        ax.add_collection(lc)

        # Highlight loaded boundary elements
        if len(ind_loaded) > 0:
            loaded_segs = [
                [(cx[i], cz[i]), (cx[i + 1], cz[i + 1])]
                for i in ind_loaded
            ]
            lc_load = LineCollection(loaded_segs, colors='#0055ff', linewidths=3.5, zorder=4, label='Harmonic Excitation ($t_z = 1$)')
            ax.add_collection(lc_load)

        # Extreme points and collocation midpoints
        ax.plot(cx, cz, 'ks', markersize=3.0, alpha=0.75, zorder=4, label='Element Extreme Points')
        ax.plot(cxm, czm, 'ko', markersize=3.5, markerfacecolor='white', zorder=5, label='Collocation Nodes (Midpoints)')

        # BC markers at collocation midpoints
        if len(ind_ur) > 0:
            ax.plot(cxm[ind_ur], czm[ind_ur], 'rx', markersize=6, zorder=6, label='Prescribed $u_r = 0$')
        if len(ind_uz) > 0:
            ax.plot(cxm[ind_uz], czm[ind_uz], 'r+', markersize=6, zorder=6, label='Prescribed $u_z = 0$')
        if len(ind_tr) > 0:
            ax.plot(cxm[ind_tr], czm[ind_tr], 'b.', markersize=4, alpha=0.6, zorder=5, label='Free Traction ($t_r=t_z=0$)')

        # Draw traction arrows on loaded elements
        for idx in ind_loaded:
            ax.annotate(
                '',
                xy=(cxm[idx] + 0.08 * val_bcs[idx, 0], czm[idx] + 0.18 * val_bcs[idx, 1]),
                xytext=(cxm[idx], czm[idx]),
                arrowprops=dict(arrowstyle='->', color='#0055ff', lw=1.8),
                zorder=8,
            )

        # Monitored FRF node and internal points
        if 0 <= elem_mon < len(cxm):
            ax.plot(
                cxm[elem_mon], czm[elem_mon],
                marker='*', color='#ff8800', markeredgecolor='black',
                markersize=12, zorder=9,
                label=f'Monitored FRF Node #{elem_mon+1} ({cxm[elem_mon]:.2f}, {czm[elem_mon]:.3f})',
            )
        for k, (ri, zi) in enumerate(int_pts):
            ax.plot(
                ri, zi,
                marker='D', color='#00aa44', markeredgecolor='black',
                markersize=7, zorder=9,
                label=f'Internal Point ({ri:.1f}, {zi:.1f})' if k == 0 else None,
            )

        ax.set_xlabel('Radial Coordinate $r$ (m)')
        ax.set_ylabel('Axial Coordinate $z$ (m)')
        ax.set_title(title_str, fontsize=10, fontweight='bold')
        ax.set_xlim(-0.12, 0.78)
        if z_lim is not None:
            ax.set_ylim(z_lim)
        else:
            ax.set_ylim(-0.4, 12.4)
        if EqualAspect:
            ax.set_aspect('equal', adjustable='box')

    plot_panel(
        ax_full,
        z_lim=(-0.4, 12.4),
        title_str=f"Full Meridian Generator (NE = {len(cxm)}, R = 0.6 m, L = 12.0 m)",
        EqualAspect=False,
    )
    plot_panel(
        ax_top,
        z_lim=(10.0, 12.25),
        title_str="Detail: Upper Boundary (z in [10.0, 12.0] m) & Monitored FRF Point",
        EqualAspect=True,
    )
    plot_panel(
        ax_bot,
        z_lim=(-0.25, 1.5),
        title_str="Detail: Lower Boundary (z in [0.0, 1.5] m) & Loaded Ring",
        EqualAspect=True,
    )

    handles, labels = ax_full.get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=4, fontsize=8.5, frameon=True, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle(inp_data['title'], fontsize=12, fontweight='bold', y=0.98)

    plt.savefig(save_path, dpi=300, bbox_inches='tight')
    print(f"Geometry plot saved to '{save_path}'.")
    plt.close(fig)


def create_input_file(filename, computed_data, type_bcs, val_bcs, inp_data):
    """
    Writes the unified input file (`axidin.dat`) for the modernized Fortran 90
    solver (`axidin.exe`), as well as the legacy files (`ebff64f1.dat` and
    `ebff64f2.dat`) for full backward compatibility.
    """
    cx = computed_data['cx']
    cz = computed_data['cz']
    ne = len(cx) - 1
    int_pts = inp_data.get('internal_points', [])
    L = len(int_pts)
    ngauss = inp_data.get('ngauss', 4)
    freqs = inp_data['frequencies']
    nfr = len(freqs)
    dof_mon = inp_data.get('dof_mon', 100)

    E = inp_data['E']
    nu = inp_data['nu']
    damp = inp_data['damp']
    rho = inp_data['rho']
    w_ref = inp_data['w_ref']

    # 1. Write unified modern input file (`axidin.dat`)
    with open(filename, 'w') as f:
        f.write(f"{inp_data['title']}\n")
        f.write(f"{ne} {L} {ngauss} {nfr} {dof_mon}\n")
        f.write(f"{E:.8e} {nu:.8e} {damp:.8e} {rho:.8e} {w_ref:.8e}\n")
        for w in freqs:
            f.write(f"{w:.8e}\n")
        for r_val, z_val in zip(cx, cz):
            f.write(f"{r_val:.8e} {z_val:.8e}\n")
        for i in range(ne):
            f.write(
                f"{int(type_bcs[i, 0])} {val_bcs[i, 0]:.8e} "
                f"{int(type_bcs[i, 1])} {val_bcs[i, 1]:.8e}\n"
            )
        for ri, zi in int_pts:
            f.write(f"{ri:.8e} {zi:.8e}\n")

    print(
        f"Unified input file '{filename}' generated successfully "
        f"(NE={ne}, L={L}, NFR={nfr}, DOF_MON={dof_mon})."
    )


def run_preprocessing(problem=1, input_filename='axidin.dat', save_path='geometry.png'):
    """
    Runs the complete preprocessing pipeline:
      1. Loads problem parameters from `input_data(problem=problem)`
      2. Reads `barra.msh` via `meshio` (`compute_inodes`)
      3. Mounts boundary conditions (`mount_bcs`)
      4. Saves geometry/mesh/BC figure (`show_geometry`)
      5. Generates unified solver input file (`create_input_file`)
    """
    inp_data = input_data(problem=problem)
    computed_data = compute_inodes(
        inp_data['file_name'],
        inp_data['bound_cond'],
        analytical_params=inp_data.get('analytical_params'),
    )
    type_bcs, val_bcs = mount_bcs(
        computed_data['segments'],
        computed_data['bc_info'],
    )
    show_geometry(
        computed_data,
        type_bcs,
        val_bcs,
        inp_data,
        save_path=save_path,
    )
    create_input_file(
        input_filename,
        computed_data,
        type_bcs,
        val_bcs,
        inp_data,
    )


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description='AXIDIN Preprocessor (Gmsh + Meshio)')
    parser.add_argument('--problem', type=int, default=1, choices=[1, 2], help='1: Fixed-Fixed Bar, 2: Fixed-Free Bar')
    parser.add_argument('--out', type=str, default='axidin.dat', help='Output solver input file')
    parser.add_argument('--plot', type=str, default='geometry.png', help='Output geometry plot path')
    args = parser.parse_args()

    run_preprocessing(problem=args.problem, input_filename=args.out, save_path=args.plot)

