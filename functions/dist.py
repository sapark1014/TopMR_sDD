import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import gudhi as gd
import numpy as np
from matplotlib.collections import PolyCollection, LineCollection
from itertools import combinations
import glob
import os
from save_as_fig import save_pgm, save_matrix_to_figure, save_distmap_to_figure
# from TDA import compute_persistence_Rips, compute_persistence_alpha, compute_persistence_WRips, compute_persistence_DTMRips, test, compute_local_density_weight
import uni_const
import copy
from matplotlib.colors import ListedColormap
from matplotlib.colors import LinearSegmentedColormap
import cv2
import skfmm
from QuadtreeNode import QuadtreeNode, insert_data, count_data_in_leaf_nodes, search_nodes_containing_point, find_deepest_node, find_deepest_node_empty, print_data_in_node
import random
import multiprocessing
from functools import partial
from multiprocessing import Manager

# Function to calculate the area of a triangle
def triangle_area(tri):
    x1, y1 = tri[0]
    x2, y2 = tri[1]
    x3, y3 = tri[2]
    return 0.5 * abs(x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2))

def create_mask_parallel(complex, simplex_tree, persistence, folder_name, label, points, max_len, scale=-1):
    print('(Parallel processing) Mask of', label, 'with max len=', max_len)

    error = 0
    
    list_x = [p[0] for p in points]
    list_y = [p[1] for p in points]
    x = np.array(list_x)
    y = np.array(list_y)

    num_tri = 0
    for simplex in simplex_tree.get_skeleton(2):
        if len(simplex[0]) == 3:
            if simplex[1] <= max_len:
                num_tri = num_tri + 1

    print('Processing triangles...')
    if(num_tri ==0):
      null_mat = np.zeros((1,1))
      error = 1
      return null_mat, error 

    tri_indices = np.zeros((num_tri, 3), dtype=int)
    i = 0
    for simplex in simplex_tree.get_skeleton(2):
        if len(simplex[0]) == 3:
            if simplex[1] <= max_len:
                idx1, idx2, idx3 = simplex[0]
                tri_indices[i] = [idx1, idx2, idx3]
                i = i + 1

    tri_vertices = np.stack([x[tri_indices], y[tri_indices]], axis=-1)

    # Divide tri_vertices into chunks
    num_proc = multiprocessing.cpu_count() 
    print('Starting parallel processing...')

    # Create a list of (triangle, area) pairs
    tri_area_pairs = [(tri, triangle_area(tri)) for tri in tri_vertices]

    # Sort the pairs by area in descending order (largest to smallest)
    tri_area_pairs.sort(key=lambda x: x[1], reverse=True)

    # Extract the sorted triangles
    sorted_triangles = [pair[0] for pair in tri_area_pairs]

    # Define the number of groups
    num_groups = num_proc  # You can adjust this number as needed

    # Calculate the number of triangles in each group
    group_size = len(sorted_triangles) // num_groups

    new_triangles = []

    if(group_size == 0):
       new_triangles = sorted_triangles
    else:
      # Create a new list of triangles
      new_triangles = []

      # Iterate to create the new list
      for i in range(len(sorted_triangles)):
          new_index = (i % group_size) * num_groups + i // group_size
          new_triangles.insert(new_index, sorted_triangles[i])
        
    print(f'Processing chunk {i+1}...')

    def point_in_triangle(x, y, triangle):
      # This function checks if the point (x, y) is inside the given triangle.
      p0, p1, p2 = triangle
      detT = (p1[1] - p2[1]) * (p0[0] - p2[0]) + (p2[0] - p1[0]) * (p0[1] - p2[1])

      if detT != 0.0:
        alpha = ((p1[1] - p2[1]) * (x - p2[0]) + (p2[0] - p1[0]) * (y - p2[1])) / detT
        beta = ((p2[1] - p0[1]) * (x - p2[0]) + (p0[0] - p2[0]) * (y - p2[1])) / detT
        gamma = 1 - alpha - beta
      else:
        alpha = -1
        beta = -1
        gamma = -1

      return alpha >= 0 and beta >= 0 and gamma >= 0

    # Create a function to process triangles
    def process_triangle(matrix, triangles, i):
        print('Creating mask...')
        for tri in triangles:
          x_coord = [vt[0] for vt in tri]
          y_coord = [vt[1] for vt in tri]
          min_x, max_x = np.min(x_coord), np.max(x_coord)
          min_y, max_y = np.min(y_coord), np.max(y_coord)

          for i in range(int(min_x), int(max_x) + 1):
              for j in range(int(min_y), int(max_y) + 1):
                  if matrix[i, j] == 0:
                      if point_in_triangle(i, j, tri):
                        matrix[i, j] = 1
                          # matrix[i, j] = matrix[i, j] + 1
    
    chunk_size = num_tri // num_proc  # Each CPU will work on 3 tri_vertices
    
    if(chunk_size == 0):
      matrix = np.zeros((int(uni_const.SZ_X),int(uni_const.SZ_Y)))
      # matrix = np.zeros(img_size,img_size)

      for k, tri in enumerate(new_triangles):

        x_coord = [vt[0] for vt in tri]
        y_coord = [vt[1] for vt in tri]
        min_x, max_x = min(x_coord), max(x_coord)
        min_y, max_y = min(y_coord), max(y_coord)

        for i in range(int(min_x), int(max_x)+1):
          for j in range(int(min_y), int(max_y)+1):
            if matrix[i,j] == 0:
              if point_in_triangle(i,j,tri):
                matrix[i,j] = matrix[i,j] + 1
    else:
      tri_chunks = [new_triangles[i:i+chunk_size] for i in range(0, len(new_triangles), chunk_size)]

      shared_matrix = multiprocessing.Array('i', int(uni_const.SZ_X) * int(uni_const.SZ_Y))
      matrix = np.frombuffer(shared_matrix.get_obj(), dtype='i').reshape((int(uni_const.SZ_X), int(uni_const.SZ_Y)))

      # Create a list to store processes
      processes = []

      # Iterate through the triangles and create a process for each
      for i, tri in enumerate(tri_chunks):
          process = multiprocessing.Process(target=process_triangle, args=(matrix, tri, i))
          processes.append(process)

      # Start all processes
      for process in processes:
          process.start()

      # Wait for all processes to finish
      for process in processes:
          process.join()


    if(uni_const.SAVE_MASK):
      title = label + "_mask"
      name = f'{folder_name}/{title}.png'

      # Save the matrix to a figure or perform any other required post-processing    
      save_matrix_to_figure(matrix, name)

    return matrix, error

def create_mask(complex, simplex_tree, persistence, folder_name, label, points, max_len, scale=-1):

  error = 0

  # # Points
  list_x = [p[0] for p in points]
  list_y = [p[1] for p in points]
  x = np.array(list_x)
  y = np.array(list_y)

  # Plot the triangles
  num_tri = 0
  for simplex in simplex_tree.get_skeleton(2):
    if len(simplex[0]) == 3:
      if simplex[1] <= max_len:
        num_tri = num_tri + 1
  if(num_tri ==0):
    null_mat = np.zeros((1,1))
    error = 1
    return null_mat, error 

  # num_tri = simplex_tree.num_simplices() - num_ver - num_line  
  tri_indices = np.zeros((num_tri,3), dtype=int)
  i = 0
  for simplex in simplex_tree.get_skeleton(2):
    if len(simplex[0]) == 3:
      if simplex[1] <= max_len:
        idx1, idx2, idx3 = simplex[0]
        tri_indices[i] = [idx1,idx2,idx3]
        i = i + 1

  tri_vertices = np.stack([x[tri_indices], y[tri_indices]], axis=-1)

  matrix = np.zeros((int(uni_const.SZ_X),int(uni_const.SZ_Y)))

  def point_in_triangle(x, y, triangle):
    # This function checks if the point (x, y) is inside the given triangle.
    p0, p1, p2 = triangle
    detT = (p1[1] - p2[1]) * (p0[0] - p2[0]) + (p2[0] - p1[0]) * (p0[1] - p2[1])

    if detT != 0.0:
      alpha = ((p1[1] - p2[1]) * (x - p2[0]) + (p2[0] - p1[0]) * (y - p2[1])) / detT
      beta = ((p2[1] - p0[1]) * (x - p2[0]) + (p0[0] - p2[0]) * (y - p2[1])) / detT
      gamma = 1 - alpha - beta
    else:
      alpha = -1
      beta = -1
      gamma = -1

    return alpha >= 0 and beta >= 0 and gamma >= 0

  for k, tri in enumerate(tri_vertices):

    x_coord = [vt[0] for vt in tri]
    y_coord = [vt[1] for vt in tri]
    min_x, max_x = min(x_coord), max(x_coord)
    min_y, max_y = min(y_coord), max(y_coord)

    for i in range(int(min_x), int(max_x)+1):
      for j in range(int(min_y), int(max_y)+1):
        if matrix[i,j] == 0:
          if point_in_triangle(i,j,tri):
            matrix[i,j] = matrix[i,j] + 1

  if(uni_const.SAVE_MASK):
    if scale == -1:
      # title = filename_base + "_" + uni_const.LABEL_MAPPER[label] + "_mask"
      title = "mask"
    else:
      # title = filename_base + "_" + uni_const.LABEL_MAPPER[label] + "_" + 'scale_' + str(scale) + "_mask"
      title = "mask"
    name = folder_name + "/" + title + ".png"
    # name = folder_name +uni_const.DS + title

    save_matrix_to_figure(matrix,name)
  
  return matrix, error


def FMM(matrix, folder_name, scale=-1):
  num_rows, num_columns = matrix.shape
  print('Running Fast Marching Method...')

  image_edge = np.copy(matrix)

  for i in range(num_rows):
      for j in range(num_columns):
          if image_edge[i][j] == 1: 
              if image_edge[i-1][j] == 0 or image_edge[i+1][j] == 0 or image_edge[i][j-1] == 0 or image_edge[i][j+1] == 0:
                  image_edge[i][j] = 2

  image_edge[image_edge != 2] = 1	
  image_edge[image_edge == 2] = 0	

  distance=skfmm.distance(image_edge)

  distance[matrix == 1] = -distance[matrix == 1]

  vmin = np.min(distance)
  vmax = np.max(distance)

  if(uni_const.SAVE_DIST_FIG):
    if scale == -1:
      title = "dist"
    else:
      title = "dist"
    name = os.path.join(folder_name, f"{title}.png")

    # save_matrix_to_figure(distance,name)
    save_distmap_to_figure(distance,image_edge,name)
  
  return distance, image_edge
