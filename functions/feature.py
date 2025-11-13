import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import gudhi as gd
import numpy as np
from matplotlib.collections import PolyCollection, LineCollection
import uni_const
import cv2
import sys
import math
from uni_const import label_check
from save_as_fig import save_matrix_color
from scipy.ndimage import median_filter
from scipy.ndimage import gaussian_filter
import pandas as pd
from itertools import combinations, permutations


def dist_vs_den_diagram(den_mat, mask_mat, dist_mat, data, folder_name, label):
  num_rows, num_columns = mask_mat.shape

  tot_num = sum(len(points) for points in data.values())

  tot_num = 0
  for iter_label in data:
    if label_check(iter_label):
      continue
    tot_num += len(data[iter_label])

  feature = {}
  first = True
  bin_width = 1
  feature[(label,' ')] = bin_width
  
  # Create a figure and axis
  fig, ax = plt.subplots()

  for sec_label in data:
    
    if(label == sec_label):
      continue

    if label_check(sec_label):
      continue

    points = data[sec_label]

    xs = []
    ys = []
    for pt in points:
      i, j = int(pt[0]), int(pt[1])
      xs.append(dist_mat[i,j])
      ys.append(den_mat[i,j])

    if xs == [] or ys == []:
      continue

    key = (sec_label, 'ptx')
    if key in feature:
      feature[key].extend(xs)
      sys.exit()
    else:
      # If the key doesn't exist, create it with the bins as a new list
      feature[key] = xs
    key = (sec_label, 'pty')
    if key in feature:
      feature[key].extend(ys)
      sys.exit()
    else:
      # If the key doesn't exist, create it with the bins as a new list
      feature[key] = ys

    color = uni_const.select_label_color(sec_label)
    ax.scatter(xs, ys, label=sec_label, c=color, s=5)

  plt.xticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  plt.yticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  
  # Add a legend
  plt.legend(loc="center left", bbox_to_anchor=(1, 0.5), prop=uni_const.FONT_LEGEND)

  # Save the plot and adjust the figure size
  fig_name = f'{folder_name}/dist_vs_den.png'
  title = label
  plt.title(title, fontdict=uni_const.FONT_TITLE)
  plt.tight_layout()
  plt.savefig(fig_name, bbox_inches="tight", dpi=600)
  # plt.show()
  
  plt.close()

  name2 = f'{folder_name}/dist_vs_den_feature.txt'


  with open(name2, 'w') as file:
    for key, value in feature.items():
      # f.write(f'Data {filename_base}, Label {label}\n')
      file.write(f'{key}\n')
      file.write(f'{value}\n')


def dist_histogram(dist_mat, data, folder_name, label):
  num_rows, num_columns = dist_mat.shape

  tot_num = sum(len(points) for points in data.values())

  tot_num = 0
  for iter_label in data:
    if label_check(iter_label):
      continue
    tot_num += len(data[iter_label])

  feature = {}
  first = True
  bin_width = uni_const.SZ_BIN
  feature[(label,' ')] = bin_width
  
  for sec_label in data:
    frequency=np.zeros((num_rows,num_columns))
    
    if(label == sec_label):
      continue

    if label_check(sec_label):
      continue

    points = data[sec_label]


    for pt in points:
        frequency[int(pt[0]),int(pt[1])]=dist_mat[int(pt[0]),int(pt[1])]
        
    non_zero_frequency = frequency[frequency != 0]

    if len(non_zero_frequency) < 2:
      continue 

    max_range=np.max(non_zero_frequency)
    min_range=np.min(non_zero_frequency)

   
    MAX_N = max_range//bin_width + 1
    MIN_N = min_range//bin_width

    if MAX_N == MIN_N:
       sys.exit()


    bins = np.arange(MIN_N*bin_width, MAX_N*bin_width+bin_width, bin_width)
    hist, bins = np.histogram(non_zero_frequency, bins)

    hist=hist/tot_num

    # Check if the key exists in the feature dictionary
    key = (sec_label, 'bins')
    if key in feature:
        feature[key].extend(bins)
        sys.exit()
    else:
        # If the key doesn't exist, create it with the bins as a new list
        feature[key] = bins

    key = (sec_label,'hist')
    if key in feature:
        feature[key].extend(hist)
        sys.exit()
    else:
        # If the key doesn't exist, create it with the bins as a new list
        feature[key] = hist

    color = uni_const.select_label_color(sec_label)

    x_coord = [0.5*bin_width + val for val in bins[:-1]]
    y_val = hist.copy()
    y_val = [y_val[i]*val for i, val in enumerate(x_coord)]
    
    # plt.plot(x_coord, hist, label=sec_label, c=color)
    plt.plot(x_coord, y_val, label=sec_label, c=color)
    
  # plt.legend()
  plt.legend(loc="center left", bbox_to_anchor=(1, 0.5), prop=uni_const.FONT_LEGEND)
  plt.xticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  plt.yticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  
  title = "DistVal_all_pheno"
  name = f'{folder_name}/{title}.png'

  plt.title(title, fontdict=uni_const.FONT_TITLE)

  plt.savefig(name, bbox_inches="tight", dpi=600)
  # Close the figure explicitly
  plt.close()

  name2 = f'{folder_name}/feature.txt'

  with open(name2, 'w') as file:
    for key, value in feature.items():
      file.write(f'{key}\n')
      file.write(f'{value}\n')

  # Histograph graph
  for sec_label in data:
    frequency=np.zeros((num_rows,num_columns))
    
    if(label == sec_label):
      continue

    if label_check(sec_label):
      continue

    points = data[sec_label]


    for pt in points:
        frequency[int(pt[0]),int(pt[1])]=dist_mat[int(pt[0]),int(pt[1])]
        
    non_zero_frequency = frequency[frequency != 0]

    if len(non_zero_frequency) < 2:
      continue 

    max_range=np.max(non_zero_frequency)
    min_range=np.min(non_zero_frequency)

    MAX_N = max_range//bin_width + 1
    MIN_N = min_range//bin_width

    bins = np.arange(MIN_N*bin_width, MAX_N*bin_width+bin_width, bin_width)
    hist, bins = np.histogram(non_zero_frequency, bins)

    hist=hist/tot_num
    color = uni_const.select_label_color(sec_label)

    x_coord = [0.5*bin_width + val for val in bins[:-1]]

    plt.plot(x_coord, hist, label=sec_label, c=color)
    
  plt.legend(loc="center left", bbox_to_anchor=(1, 0.5), prop=uni_const.FONT_LEGEND)
  plt.xticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  plt.yticks(fontfamily=uni_const.FONT_AXIS['family'], fontsize=uni_const.FONT_AXIS['size'], fontweight=uni_const.FONT_AXIS['weight'], color=uni_const.FONT_AXIS['color'])
  
  title = "Histo_all_pheno"
  name = f'{folder_name}/{title}.png'

  plt.title(title, fontdict=uni_const.FONT_TITLE)

  plt.savefig(name, bbox_inches="tight", dpi=600)
  # Close the figure explicitly
  plt.close()

def compute_density_map(points, folder_name, label):

  den_mat = np.zeros((int(uni_const.SZ_X),int(uni_const.SZ_Y)))
 
  phi = 2 * uni_const.CELL_DIAMETER
  kernel_window_size = 4 * phi  # = 8 * CELL_DIAMETER
 
  if kernel_window_size % 2 == 0:  # Check if it's even
    kernel_window_size += 1  # Increment by 1 to make it odd
    
  pad_size = int((kernel_window_size-1)/2)
  pad_den_mat = np.pad(den_mat, int(pad_size), mode='constant', constant_values=0)
 
  kernel = np.zeros((kernel_window_size, kernel_window_size))
  center = kernel_window_size // 2

  sigma = kernel_window_size*0.2
  for i in range(kernel_window_size):
    for j in range(kernel_window_size):
      x, y = i - center, j - center
      kernel[i, j] = np.exp(-(x**2 + y**2) / (2 * sigma**2))

  kernel = kernel / (2 * np.pi * sigma**2)
  kernel = kernel / kernel.sum()

  for pt in points:
    x, y = pt[0], pt[1]
    stx = int(x)
    sty = int(y)
    pad_den_mat[stx:stx+kernel_window_size,sty:sty+kernel_window_size] += kernel

  den_mat = pad_den_mat[pad_size:-pad_size, pad_size:-pad_size]

  sigma = kernel_window_size*0.1  # Standard deviation (adjust as needed)
  blurred_result = gaussian_filter(den_mat, sigma=sigma)
  den_mat = blurred_result 

  return den_mat
