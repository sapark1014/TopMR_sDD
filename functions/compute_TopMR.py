import os
import matplotlib.pyplot as plt
import gudhi as gd
import numpy as np
import uni_const
from TDA import compute_persistence_WRips
from vis_sim_comp import vis_sim_comp
from dist import create_mask, FMM
from feature import dist_histogram, compute_density_map, dist_vs_den_diagram
from save_as_fig import save_distmap_points_figure, save_denmat_points_figure

def run_analysis(points_1, points_2, save_folder, label_1='Tumor', label_2='Icell', save_figures=True):
    """
    Run TopMR analysis on two point clouds
    
    Args:
        points_1: Coordinates of source phenotype cells (numpy array)
        points_2: Coordinates of target phenotype cells (numpy array)
        save_folder: Folder to save results
        label_1: Label for source phenotype (default: 'Tumor')
        label_2: Label for target phenotype (default: 'Icell')
        save_figures: Whether to save visualization figures (default: True)
    """
    
    os.makedirs(save_folder, exist_ok=True)

    tumor_points = list(map(tuple, points_1))
    immune_points = list(map(tuple, points_2))

    # Set domain size
    max_x = max([p[0] for p in tumor_points] + [0])
    max_y = max([p[1] for p in tumor_points] + [0])
    
    max_x_immune = max([p[0] for p in immune_points] + [0])
    max_y_immune = max([p[1] for p in immune_points] + [0])
    
    if max_x < max_x_immune:
        max_x = max_x_immune
    if max_y < max_y_immune:
        max_y = max_y_immune

    uni_const.SZ_X = max_x + 2
    uni_const.SZ_Y = max_y + 2
    print('Setting domain size...')
    uni_const.MAX_VALUE = max(uni_const.SZ_X, uni_const.SZ_Y)

    # Save point cloud visualization
    if save_figures:
        plt.figure(figsize=(6, 6))
        plt.scatter(points_1[:, 0], points_1[:, 1], c='#FF7F50', s=10, label=label_1, alpha=0.6)
        plt.scatter(points_2[:, 0], points_2[:, 1], c='#008080', s=10, label=label_2, alpha=0.6)
        plt.gca().set_aspect('equal')
        plt.xticks([])  # Remove x-axis ticks and labels
        plt.yticks([])  # Remove y-axis ticks and labels
        plt.xlim(0, max_x)
        plt.ylim(0, max_y)
        plt.tight_layout()
        plt.savefig(os.path.join(save_folder, 'ptcloud.png'), bbox_inches='tight', dpi=600)
        plt.close()
        plt.close('all')
    
    # TDA analysis
    print('Computing topological features...')
    uni_const.compute_top_res(tumor_points)
    complex, simplex_tree, persistence = compute_persistence_WRips(tumor_points, uni_const.THR_EP)
    betti_numbers = simplex_tree.betti_numbers()
    print('Computing Betti numbers...')

    # Save Persistence barcode/diagram
    if save_figures and hasattr(uni_const, 'SAVE_PERSIST_BAR') and uni_const.SAVE_PERSIST_BAR:
        fig, ax = plt.subplots()
        gd.plot_persistence_barcode(persistence, legend=True)
        plt.savefig(os.path.join(save_folder, 'barcode.png'), bbox_inches="tight", dpi=300)
        plt.close(fig)
        
    if save_figures and hasattr(uni_const, 'SAVE_PERSIST_DIAG') and uni_const.SAVE_PERSIST_DIAG:
        fig, ax = plt.subplots()
        gd.plot_persistence_diagram(persistence, legend=True, max_intervals=simplex_tree.num_simplices())
        plt.savefig(os.path.join(save_folder, 'diagram.png'), bbox_inches="tight", dpi=300)
        plt.close(fig)

    # Save simplicial complex, distance map, density map, histogram (primary component only)
    all_pts = []
    for pers in persistence:
        if pers[0] == 1:
            x = pers[1]
            if x[0] + x[1] != float('inf'):
                all_pts.append([abs(x[0]-x[1]), x])
                
    if all_pts:
        print('Computing distance and density maps...')
        pt = sorted(all_pts, key=lambda x: x[0], reverse=True)[0][1]
        length_limit = min(0.5*(pt[0]+pt[1]), uni_const.TRI_SIDE_LENGTH_LIMIT)
        
        if save_figures:
            vis_sim_comp(complex, simplex_tree, persistence, save_folder, label_1, tumor_points, length_limit, scale=0, pointsize=1)
        
        mask_mat, error = create_mask(complex, simplex_tree, persistence, save_folder, label_1, tumor_points, length_limit)
        
        if not error:
            distance, image_edge = FMM(mask_mat, save_folder, label_1)
            
            if save_figures:
                save_distmap_points_figure(distance, image_edge, {label_1: tumor_points, label_2: immune_points}, save_folder, label_1)
            
            den_mat = compute_density_map(tumor_points, save_folder, label_1)
            
            if save_figures:
                save_denmat_points_figure(den_mat, image_edge, {label_1: tumor_points, label_2: immune_points}, save_folder, label_1)
            
            # Always compute dist_vs_den features (needed for PCA)
            dist_vs_den_diagram(den_mat, mask_mat, distance, {label_1: tumor_points, label_2: immune_points}, save_folder, label_1)
            
    print(f'Analysis completed: {save_folder}')