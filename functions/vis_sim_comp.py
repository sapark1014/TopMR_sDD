import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import gudhi as gd
import numpy as np
from matplotlib.collections import PolyCollection, LineCollection
from itertools import combinations
import glob
import os
# from TDA import compute_persistence_Rips, compute_persistence_alpha, compute_persistence_WRips, compute_persistence_DTMRips, test, compute_local_density_weight
import uni_const
import copy
from matplotlib.colors import ListedColormap
from matplotlib.colors import LinearSegmentedColormap

def vis_sim_comp(complex, simplex_tree, persistence, folder_name, label, points, max_len, scale=-1, pointsize=1):

  fig, ax = plt.subplots()

  # # Plot the points
  list_x = [p[0] for p in points]
  list_y = [p[1] for p in points]
  x = np.array(list_x)
  y = np.array(list_y)
  print('Visualizing simplicial complex...')

  # Initialize counters for Betti-0 and Betti-1
  betti_0 = 0
  betti_1 = 0

  # Iterate through the persistence diagram to count relevant intervals
  for pers in persistence:
    if pers[0] == 0:
      interval = pers[1]
      if(interval[0] <= max_len and max_len <= interval[1]):
        betti_0 += 1
    if pers[0] == 1:
      interval = pers[1]
      if(interval[0] <= max_len and max_len <= interval[1]):
        betti_1 += 1

  betti_numbers = [betti_0, betti_1]
  ax.set_xlim(0,uni_const.SZ_X)
  ax.set_ylim(0,uni_const.SZ_Y)
  ax.set_aspect('equal')
  ax.scatter(x, y, label=label, color='gray', s=pointsize)

  num_line = 0
  lines_xy = []
  for simplex in simplex_tree.get_skeleton(1):
    if len(simplex[0]) == 2:
      if simplex[1] <= max_len:
        idx1, idx2 = simplex[0]
        lines_xy.append( ((x[idx1], y[idx1]), (x[idx2], y[idx2])) )

  num_line = len(lines_xy)
  # Create a LineCollection object with the list of (x,y) coordinates and set properties
  line_collection = LineCollection(lines_xy, colors='gray', linewidth=0.2, alpha=0.2)
  ax.add_collection(line_collection)

  # Plot the triangles
  num_tri = 0
  for simplex in simplex_tree.get_skeleton(2):
    if len(simplex[0]) == 3:
      if simplex[1] <= max_len:
        num_tri = num_tri + 1 

  tri_indices = np.zeros((num_tri,3), dtype=int)
  i = 0
  for simplex in simplex_tree.get_skeleton(2):
    if len(simplex[0]) == 3:
      if simplex[1] <= max_len:
        idx1, idx2, idx3 = simplex[0]
        tri_indices[i] = [idx1,idx2,idx3]
        i = i + 1

  tri_vertices = np.stack([x[tri_indices], y[tri_indices]], axis=-1)
  cmap = plt.get_cmap('plasma')
  
  tri_collection = PolyCollection(tri_vertices, facecolors='#FF7F50', edgecolors='none', alpha=0.2)

  # Add the PolyCollection to the axis
  ax.add_collection(tri_collection)

  title = label
  name = f'{folder_name}/{title}.png'
  fig.tight_layout()
  fig.savefig(name, bbox_inches="tight",dpi=600)
  plt.close(fig)
  plt.close()

  # Free up memory used by variables
  points = None
  complex = None
  simplex_tree = None
  persistence = None
