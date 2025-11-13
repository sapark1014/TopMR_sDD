import matplotlib.pyplot as plt
import numpy as np
import os
import sys
import pandas as pd
from sklearn.decomposition import PCA
import uni_const
from uni_const import label_check, read_feature
import argparse

def run_on_folder(working_path, label_src='Malignant', save_figures=True):
    """
    Run PCA analysis on a single folder
    
    Args:
        working_path: Path to the folder containing dist_vs_den_feature.txt
        label_src: Source label for analysis (default: 'Malignant')
        save_figures: Whether to save visualization figures (default: True)
    """
    
    # Automatically extract target label from folder name (e.g., Malignant_MP)
    folder_name = os.path.basename(working_path)
    if '_' in folder_name:
        lable_trg = folder_name.split('_', 1)[-1]
    else:
        lable_trg = 'Icell'  # fallback
    
    filename = 'dist_vs_den_feature.txt'
    file_path = os.path.join(working_path, filename)

    print(f'Processing: {working_path}')
    if not os.path.exists(file_path):
        print(f'File not found: {file_path}')
        return

    ftr_smp = {}
    try:
        read_feature(ftr_smp, working_path, filename)
    except FileNotFoundError:
        print('Reading error:', filename)
        return

    for key, item in ftr_smp.items():
        if key[0] != label_src:
            continue
        the_key = (key[0], key[1])

        if key[2] == 'ptx':
            uni_const.NUM_PT_PP[the_key] = max(
                uni_const.NUM_PT_PP.get(the_key, 0),
                len(item)
            )
            neg_item = np.clip(np.array(item), -np.inf, 0)
            pos_item = np.clip(np.array(item), 0, np.inf)

            uni_const.NegMAXX_VAL_PP[the_key] = max(
                uni_const.NegMAXX_VAL_PP.get(the_key, 0),
                np.max(np.abs(neg_item))
            )
            uni_const.PosMAXX_VAL_PP[the_key] = max(
                uni_const.PosMAXX_VAL_PP.get(the_key, 0),
                np.max(pos_item)
            )
        elif key[2] == 'pty':
            uni_const.MAXY_VAL_PP[the_key] = max(
                uni_const.MAXY_VAL_PP.get(the_key, 0),
                np.max(item)
            )

    # Extract the corresponding target (e.g., CD8+ T, CD8- T, MP)
    ftr_smp = {
        key: val for key, val in ftr_smp.items()
        if key[1] == lable_trg and key[2] in {'ptx', 'pty'}
    }

    ftr_smp_vec = {'sample': ftr_smp}
    smp_len = len(ftr_smp_vec)

    # Construct phenotype pairs
    pheno_pairs = list(uni_const.LABEL_MAPPER.keys())
    from itertools import permutations
    permutations_list = list(permutations(pheno_pairs, 2))
    pair_list = []
    for pair in permutations_list: 
        label1, label2 = pair
        if label_check(label1=label1, label2=label2):
            continue
        pair_list.append([label1,label2])
    pair_list = []
    for key in uni_const.NUM_PT_PP:
        pair_list.append(list(key))
    ftr_len_PP = {}
    ftr_len = 0
    for label1, label2 in pair_list:
        val = uni_const.NUM_PT_PP[(label1, label2)]
        ftr_len_PP[(label1, label2)] = val
        ftr_len += val


    scale = 0.5 * (uni_const.G_MAXX_POS_VAL + uni_const.G_MAXX_NEG_VAL) / uni_const.G_MAXY_VAL

    num_of_rows = smp_len
    num_of_columns = ftr_len + 1

    dataX_ftr_mat = np.zeros((num_of_rows, num_of_columns), dtype=object)
    dataY_ftr_mat = np.zeros((num_of_rows, num_of_columns), dtype=object)
    main_column_names_X = []
    main_column_names_Y = []
    for label1, label2 in pair_list:
        for k in range(0, uni_const.NUM_PT_PP[(label1,label2)]):
            name = label1 + '_' + label2 + '_' + 'X_'+str(k+1)
            main_column_names_X.append(name)
            name = label1 + '_' + label2 + '_' + 'Y_'+str(k+1)
            main_column_names_Y.append(name)
    column_names_X = ['Sample ID'] + main_column_names_X
    column_names_Y = ['Sample ID'] + main_column_names_Y

    uni_const.G_META_DATA = {}
    uni_const.G_PTS_DATA = {}
    k = 0
    for i, sample in enumerate(ftr_smp_vec.keys()):
        sample_id = f"Sample_{i+1:02d}"
        ftr_smp = ftr_smp_vec[sample]
        row_data_X = [sample_id]
        row_data_Y = [sample_id]
        if sample_id not in uni_const.G_PTS_DATA:
            uni_const.G_PTS_DATA[sample_id] = {}
        for label1, label2 in pair_list:
            key_ptx = (label1, label2, 'ptx')
            key_pty = (label1, label2, 'pty')
            ftr_vec_X = np.zeros(int(uni_const.NUM_PT_PP[(label1, label2)]), dtype=float)
            ftr_vec_Y = np.zeros(int(uni_const.NUM_PT_PP[(label1, label2)]), dtype=float)
            if key_ptx in ftr_smp and key_pty in ftr_smp:
                ptx = np.array(ftr_smp[key_ptx])
                pty = np.array(ftr_smp[key_pty])
                neg_ptx = np.clip(ptx, -np.inf, 0)
                pos_ptx = np.clip(ptx, 0, np.inf)
                ptx = neg_ptx + pos_ptx  # combine again after clipping
                for i, val in enumerate(ptx):
                    ftr_vec_X[i] = val
                for j, val in enumerate(pty):
                    ftr_vec_Y[j] = val
                if len(pty) != len(ptx):
                    sys.exit()
                if label2 not in uni_const.G_PTS_DATA[sample_id]:
                    uni_const.G_PTS_DATA[sample_id][label2] = [
                        (ptx[i], scale * pty[i])
                        for i in range(len(pty))
                    ]
                else:
                    uni_const.G_PTS_DATA[sample_id][label2].extend([
                        (ptx[i], scale * pty[i])
                        for i in range(len(pty))
                    ])
            row_data_X.extend(ftr_vec_X)
            row_data_Y.extend(ftr_vec_Y)
        row_data_sublist = row_data_X[1:]
        check_vec = np.array(row_data_sublist)
        if np.dot(check_vec, check_vec) < uni_const.SMALL_LEN_FEATURE ** 2:
            continue
        row_data_sublist = row_data_Y[1:]
        check_vec = np.array(row_data_sublist)
        if np.dot(check_vec, check_vec) < uni_const.SMALL_LEN_FEATURE ** 2:
            continue
        dataX_ftr_mat[k] = row_data_X
        dataY_ftr_mat[k] = row_data_Y
        k += 1
    smp_len_in_use = k
    dataX_ftr_mat = dataX_ftr_mat[:smp_len_in_use, :]
    dataY_ftr_mat = dataY_ftr_mat[:smp_len_in_use, :]
    pdX_ftr_mat = pd.DataFrame(dataX_ftr_mat, columns=column_names_X)
    pdY_ftr_mat = pd.DataFrame(dataY_ftr_mat, columns=column_names_Y)
    feature_matrix_X = pdX_ftr_mat.iloc[:, 1:].values.astype('float64')
    feature_matrix_Y = pdY_ftr_mat.iloc[:, 1:].values.astype('float64')

    sim_lab_names = [lable_trg]
    ext_list = ['mean x', 'mean y', 'e1 x', 'e1 y', 'e2 x', 'e2 y']
    main_column_names = [f'{label} {ext}' for label in sim_lab_names for ext in ext_list]
    data_ftr_mat = np.zeros((smp_len, len(main_column_names)), dtype=object)

    N = len(ftr_smp_vec)  # Number of samples
    min_ptx_arr = np.full(N, np.nan)
    max_ptx_arr = np.full(N, np.nan)

    for n, sample in enumerate(ftr_smp_vec.keys()):
        shift = 0
        gpt = {}
        for label1, label2 in pair_list:
            num_pt = uni_const.NUM_PT_PP[(label1, label2)]
            ptx = feature_matrix_X[n, shift:shift+num_pt]
            pty = feature_matrix_Y[n, shift:shift+num_pt] * scale
            shift += num_pt
            zero_indices = np.where((ptx == 0) & (pty == 0))[0][::-1]
            for idx in zero_indices:
                if ptx[idx] != 0 or pty[idx] != 0:
                    break
                ptx = np.delete(ptx, idx)
                pty = np.delete(pty, idx)
            if label2 not in gpt:
                gpt[label2] = [(ptx[i], pty[i]) for i in range(len(pty))]
            else:
                gpt[label2].extend([(ptx[i], pty[i]) for i in range(len(pty))])
        gval = {}
        if save_figures:
            for key in gpt:
                if len(gpt[key]) <= 2:
                    gval[key] = [np.nan] * len(ext_list)
                else:
                    ptx, pty = zip(*gpt[key])
                    # --- Record min/max here ---
                    if key == lable_trg:
                        min_ptx_arr[n] = np.min(ptx)
                        max_ptx_arr[n] = np.max(ptx)
                    mean_x = np.mean(ptx)
                    mean_y = np.mean(pty)
                    cpt = np.stack([ptx - mean_x, pty - mean_y], axis=1)
                    pca = PCA(n_components=2)
                    pca.fit(cpt)
                    eigenvectors = pca.components_
                    eigenvalues = pca.explained_variance_
                    e1 = np.sqrt(eigenvalues[0]) * eigenvectors[0]
                    e2 = np.sqrt(eigenvalues[1]) * eigenvectors[1]
                    gval[key] = [mean_x, mean_y, *e1, *e2]
                    # Save PCA Plot
                    plt.figure(figsize=(6, 6))
                    plt.scatter(ptx, pty, s=25, alpha=0.5, c='#008080')
                    plt.quiver(mean_x, mean_y, *e1, color='#222222', scale=1, scale_units='xy', angles='xy', width=0.01, headwidth=4, headlength=6, label=r'$\mathbf{e}_{1}$')
                    plt.quiver(mean_x, mean_y, *e2, color="#B8B8B8", scale=1, scale_units='xy', angles='xy', width=0.01, headwidth=4, headlength=6, label=r'$\mathbf{e}_{2}$')
                    plt.axvline(x=0, color='red', linestyle=':', linewidth=1.5)
                    plt.xlabel('Distance', fontsize=16)
                    plt.ylabel('Density', fontsize=16)
                    plt.legend()
                    plt.tight_layout()
                    plt.savefig(os.path.join(working_path, 'pca_plot.png'), bbox_inches='tight', dpi=600)
                    plt.close()
            # Store results for each aggregated immune cell types in feature_table under lable_trg
            sample_features = gval.get(lable_trg, [np.nan]*len(main_column_names))
            data_ftr_mat[n, :] = sample_features

    pca_df = pd.DataFrame(data_ftr_mat, columns=main_column_names)
    pca_df.insert(0, 'Sample ID', list(ftr_smp_vec.keys()))
    pca_df['ptx_min'] = min_ptx_arr
    pca_df['ptx_max'] = max_ptx_arr
    pca_df.to_csv(os.path.join(working_path, "feature_table.txt"), sep='\t', index=False)
    print(f"Saved: {os.path.join(working_path, 'feature_table.txt')}")

def main(root_dir=None, label_src='Malignant', save_figures=True):
    """
    Main function for PCA analysis
    
    Args:
        root_dir: Root directory containing TopMR results (default: result_TopMR)
        label_src: Source label for analysis (default: 'Malignant')
        save_figures: Whether to save visualization figures (default: True)
    """
    
    # Set default root directory if not specified
    if root_dir is None:
        script_dir = os.path.dirname(os.path.abspath(__file__))
        parent_dir = os.path.dirname(script_dir)
        root_dir = os.path.join(parent_dir, "result_TopMR")
    
    print(f"Searching for results in: {root_dir}")
    
    # Search all subfolders for automatic analysis
    for dirpath, dirnames, filenames in os.walk(root_dir):
        if 'dist_vs_den_feature.txt' in filenames:
            print(f"\n--- Running PCA for: {dirpath} ---")
            run_on_folder(dirpath, label_src=label_src, save_figures=save_figures)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="PCA analysis for TopMR results"
    )
    
    parser.add_argument(
        "--root_dir",
        type=str,
        default=None,
        help="Root directory containing TopMR results (default: result_TopMR)"
    )
    
    parser.add_argument(
        "--label_src",
        type=str,
        default="Malignant",
        help="Source label for analysis (default: Malignant)"
    )
    
    parser.add_argument(
        "--save_figures",
        type=str,
        default="True",
        help="Whether to save visualization figures (default: True)"
    )
    
    args = parser.parse_args()
    
    # Convert string to boolean
    save_figs = args.save_figures.lower() in ('true', '1', 'yes')
    
    main(
        root_dir=args.root_dir,
        label_src=args.label_src,
        save_figures=save_figs
    )