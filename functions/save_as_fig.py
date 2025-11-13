import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import gudhi as gd
import numpy as np
from itertools import combinations
import glob
import os
# from open import read_data_file, compute_scale
import uni_const
import cv2
from matplotlib.font_manager import FontProperties

def save_as_fig_phenotype(folder_name, filename_base, label, points):

  color = uni_const.select_label_color(label)

  # Create a figure and axis
  fig, ax = plt.subplots()

  xs = [p[0] for p in points]
  ys = [p[1] for p in points]
  ax.scatter(xs, ys, label=label, c=color, s=5)
  ax.set_xlim(0,uni_const.SZ_X)
  ax.set_ylim(0,uni_const.SZ_Y)
  ax.set_aspect('equal')
  plt.xticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  plt.yticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  
  ax.legend_ = None
  fig_name = folder_name + filename_base + '_' + uni_const.LABEL_MAPPER[label] + '.png'
  title = filename_base + ' ' + label
  plt.title(title, fontdict=uni_const.FONT_TITLE)
  plt.tight_layout()
  plt.savefig(fig_name, bbox_inches="tight", dpi=600)
  plt.close(fig)
  plt.close('all')

def save_as_fig(folder_name,filename_base, data, pointsize=3):  
  fig, ax = plt.subplots()

  for label in data:

    color = uni_const.select_label_color(label)

    points = data[label]
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    ax.scatter(xs, ys, label=label, c=color, s=pointsize)

  # Add a legend
  ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), prop=uni_const.FONT_LEGEND)
  ax.set_xlim(0,uni_const.SZ_X)
  ax.set_ylim(0,uni_const.SZ_Y)
  ax.set_aspect('equal')
  plt.xticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  plt.yticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  
  # Save the plot and adjust the figure size
  fig_name = folder_name + filename_base + '.png'
  title = filename_base + ' all phenotypes'
  plt.title(title, fontdict=uni_const.FONT_TITLE)
  plt.tight_layout()
  plt.savefig(fig_name, bbox_inches="tight",dpi=600)
  plt.close(fig)
  plt.close('all')

def save_pgm(matrix, filename):
  max_value = np.max(matrix)
  with open(filename, 'w') as f:
      f.write(f'P2\n{matrix.shape[1]} {matrix.shape[0]}\n{max_value}\n')
      for row in matrix:
          for value in row:
              f.write(f'{value} ')
          f.write('\n')

def save_matrix_to_figure(matrix, filename):
  num_rows, num_columns = matrix.shape

  rescaled_matrix = np.zeros((num_columns,num_rows))

  max_val = np.max(matrix)
  min_val = np.min(matrix)


  for i in range(0,num_rows):
    for j in range(0,num_columns):
      val = ((matrix[i,j] - min_val) * 255) / (max_val - min_val)
      rescaled_matrix[(num_columns-1)-j,i] = int(val)

  # save_pgm(matrix_save,name)
  cv2.imwrite(filename, rescaled_matrix)

def save_matrix(matrix, filename):
  num_rows, num_columns = matrix.shape

  rescaled_matrix = np.zeros((num_rows,num_columns))

  max_val = np.max(matrix)
  min_val = np.min(matrix)

  for i in range(0,num_rows):
    for j in range(0,num_columns):
      val = ((matrix[i,j] - min_val) * 255) / (max_val - min_val)
      rescaled_matrix[i,j] = int(val)

  cv2.imwrite(filename, rescaled_matrix)

def save_distmap_to_figure(dist, edge, filename):
  num_rows, num_columns = dist.shape

  rescaled_dist = np.zeros((num_columns,num_rows))
  rescaled_edge = np.zeros((num_columns,num_rows))

  max_val = np.max(dist)
  min_val = np.min(dist)

  for i in range(0,num_rows):
    for j in range(0,num_columns):
      val = dist[i,j]
      rescaled_dist[(num_columns-1)-j,i] = int(val)
      rescaled_edge[(num_columns-1)-j,i] = edge[i,j]

  
  # Create a figure and axis
  fig, ax = plt.subplots()

  plt.xticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  plt.yticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  plt.title('dist', fontdict=uni_const.FONT_TITLE)

  if abs(np.max(rescaled_dist)) > abs(np.min(rescaled_dist)):
    img_range = abs(np.max(rescaled_dist))
  
  if abs(np.max(rescaled_dist)) <= abs(np.min(rescaled_dist)):
      img_range = abs(np.min(rescaled_dist))
  cax = ax.imshow(rescaled_dist, cmap='RdBu', vmin=min_val, vmax=max_val)
  cbar = fig.colorbar(cax, fraction=0.045, pad=0.04, shrink=0.7)
  font_properties = FontProperties(family='serif', size=6, weight='normal')
  cbar.set_label('Distance', fontproperties=font_properties)
  cbar.ax.yaxis.set_tick_params(labelsize=6, color='black')  # Adjust the font properties as needed

  alpha_condition1 = 1.0  # Alpha value when image_edge is 0
  alpha_condition2 = 0.0001  # Alpha value when image_edge is not 0

  # Create a mask for the condition (image_edge equals 0)
  mask = (rescaled_edge == 0)

  # Apply different alpha values based on the condition
  alpha = np.where(mask, alpha_condition1, alpha_condition2)

  ax.imshow(rescaled_edge, cmap='binary', alpha=alpha) 
  # ax.set_title(title)

  # Save the figure as an image file
  plt.tight_layout()
  fig.savefig(filename, bbox_inches="tight", dpi=600) 
  # Close the figure explicitly
  plt.close()
  plt.close('all')


def save_distmap_points_figure(dist, edge, data, folder_name, label):
    num_rows, num_columns = dist.shape
    for sec_label in data:
        if(label == sec_label):
            continue
        points = data[sec_label]
        title = label +  "_DistMap_" + sec_label
        filename = os.path.join(folder_name, f'{title}.png')
        rescaled_dist = np.zeros((num_columns,num_rows))
        rescaled_edge = np.zeros((num_columns,num_rows))
        for i in range(0,num_rows):
            for j in range(0,num_columns):
                rescaled_dist[(num_columns-1)-j,i] = dist[i,j]
                rescaled_edge[(num_columns-1)-j,i] = edge[i,j]
        list_x = [p[0] for p in points]
        list_y = [(num_columns-1)-p[1] for p in points]
        x1 = np.array(list_x)
        y1 = np.array(list_y)
        fig, ax = plt.subplots()
        if abs(np.max(rescaled_dist)) > abs(np.min(rescaled_dist)):
            img_range = abs(np.max(rescaled_dist))
        else:
            img_range = abs(np.min(rescaled_dist))
        cax = ax.imshow(rescaled_dist, cmap='RdBu', vmin=-img_range, vmax=img_range)
        cbar = fig.colorbar(cax, fraction=0.045, pad=0.04, shrink=0.7)
        font_properties = FontProperties(family='serif', size=6, weight='normal')
        cbar.set_label('Distance', fontproperties=font_properties)
        cbar.ax.yaxis.set_tick_params(labelsize=6, color='black')
        scatter = ax.scatter(x1, y1, c='#008080', marker='o', s=15, label=sec_label)
        alpha_condition1 = 0.8
        alpha_condition2 = 0.0001
        mask = (rescaled_edge == 0)
        alpha = np.where(mask, alpha_condition1, alpha_condition2)
        ax.imshow(rescaled_edge, cmap='gray', alpha=alpha)
        ax.set_xticks([])
        ax.set_yticks([])
        plt.tight_layout()
        fig.savefig(filename, bbox_inches="tight", dpi=600)
        plt.close()
        
        fig, ax = plt.subplots()
        if abs(np.max(rescaled_dist)) > abs(np.min(rescaled_dist)):
            img_range = abs(np.max(rescaled_dist))
        else:
            img_range = abs(np.min(rescaled_dist))
        cax = ax.imshow(rescaled_dist, cmap='RdBu', vmin=-img_range, vmax=img_range)
        cbar = fig.colorbar(cax, fraction=0.045, pad=0.04, shrink=0.7)
        font_properties = FontProperties(family='serif', size=6, weight='normal')
        cbar.set_label('Distance', fontproperties=font_properties)
        cbar.ax.yaxis.set_tick_params(labelsize=6, color='black')
        alpha_condition1 = 0.8
        alpha_condition2 = 0.0001
        mask = (rescaled_edge == 0)
        alpha = np.where(mask, alpha_condition1, alpha_condition2)
        ax.imshow(rescaled_edge, cmap='gray', alpha=alpha)
        ax.set_xticks([])
        ax.set_yticks([])
        plt.tight_layout()
        fig.savefig(os.path.join(folder_name, 'distance.png'), bbox_inches="tight", dpi=600)
        plt.close()


def save_matrix_color(matrix, filename, color=cv2.COLORMAP_JET, min_max_val=None):
  num_rows, num_columns = matrix.shape

  normalized_matrix = np.zeros((num_columns,num_rows))

  if min_max_val == None:
    max_val = np.max(matrix)
    min_val = np.min(matrix)
    for i in range(num_rows):
      for j in range(num_columns):
        normalized_matrix[(num_columns-1)-j,i] = (matrix[i,j] - min_val) / (max_val - min_val)
  else:
    min_max_val = np.array(min_max_val)
    max_val = np.max(min_max_val)
    min_val = np.min(min_max_val)
    for i in range(num_rows):
      for j in range(num_columns):
        val = matrix[i,j] 
        if val < min_val:
          normalized_matrix[(num_columns-1)-j,i] = min_val
        elif val >= min_val and val < max_val:
          normalized_matrix[(num_columns-1)-j,i] = (val - min_val) / (max_val - min_val)
        else:
          normalized_matrix[(num_columns-1)-j,i] = max_val
      
  colored_matrix = cv2.applyColorMap((normalized_matrix * 255).astype(np.uint8), color)

  # Save the image
  cv2.imwrite(filename, colored_matrix)
  
def save_denmat_points_figure(den_mat, edge, data, folder_name, label):
    # save images of the distance map with points from other phenotypes

    num_rows, num_columns = den_mat.shape

    # Create a figure and axis
    fig, ax = plt.subplots()

    for sec_label in data:
        if label == sec_label:
            continue

        points = data[sec_label]
        title = label +  "_DenMap_" + sec_label
        filename = os.path.join(folder_name, f'{title}.png')

        rescaled_dist = np.zeros((num_columns, num_rows))
        rescaled_edge = np.zeros((num_columns, num_rows))

        for i in range(num_rows):
            for j in range(num_columns):
                rescaled_dist[(num_columns - 1) - j, i] = den_mat[i, j]
                rescaled_edge[(num_columns - 1) - j, i] = edge[i, j]

        list_x = [p[0] for p in points]
        list_y = [(num_columns - 1) - p[1] for p in points]
        x1 = np.array(list_x)
        y1 = np.array(list_y)

        # Overlay points on the image
        ax.scatter(x1, y1, marker='o', s=15, c='#008080', label=sec_label)
        # Display the image with a colormap and colorbar
        cax = ax.imshow(rescaled_dist, cmap='rainbow')
        cbar = fig.colorbar(cax, fraction=0.045, pad=0.04, shrink=0.7)

        font_properties = FontProperties(family='serif', size=6, weight='normal')
        cbar.set_label('Density', fontproperties=font_properties)
        cbar.ax.yaxis.set_tick_params(labelsize=6, color='black')

        # Create a mask for the condition (image_edge equals 0)
        alpha_condition1 = 0.8  # Alpha value when image_edge is 0
        alpha_condition2 = 0.0001  # Alpha value when image_edge is not 0
        mask = (rescaled_edge == 0)

        # Apply different alpha values based on the condition
        alpha = np.where(mask, alpha_condition1, alpha_condition2)
        ax.set_xticks([])
        ax.set_yticks([])
        plt.tight_layout()
        fig.savefig(filename, bbox_inches="tight", dpi=600)
        plt.close()
