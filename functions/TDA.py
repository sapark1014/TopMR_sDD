import matplotlib.pyplot as plt
import gudhi as gd
import numpy as np
from itertools import combinations
from scipy.spatial.distance import cdist
from gudhi.point_cloud.dtm import DistanceToMeasure, DTMDensity
from gudhi.weighted_rips_complex import WeightedRipsComplex
from gudhi.dtm_rips_complex import DTMRipsComplex
import math
from sklearn.decomposition import PCA
import uni_const
# from sklearn_tda import BallMapper

# Define function to compute persistent homology for a set of points
def compute_persistence_alpha(points,max_len):
    cl = gd.AlphaComplex(points)
    # value = max_len*max_len
    value = max_len
    st = cl.create_simplex_tree(max_alpha_square=value)
    pers = st.persistence()
    return cl, st, pers

def count_points_nearby(key_points, backgd_points, r):
    counts = []
    for x, y in key_points:
        count = 0
        for x2, y2 in backgd_points:
            if (x, y) != (x2, y2) and math.sqrt((x - x2) ** 2 + (y - y2) ** 2) <= r:
                count += 1
        counts.append(count)
    return counts

def compute_local_density_weight(points):
    num = float(len(points))
    # h = 2.0/math.sqrt(num)
    counts = count_points_nearby(points,points,r=uni_const.TOP_RES/math.sqrt(2.0)) 
    loc_den_w = np.array([uni_const.THR_EP*math.exp(-count) for count in counts])
    return loc_den_w

def compute_persistence_WRips(points, max_edge_len):
    dist = cdist(points,points)
    if uni_const.WEIGHTED:
      loc_den_w = compute_local_density_weight(points)
    else:
      loc_den_w = np.zeros(len(points))
    wcl = WeightedRipsComplex(distance_matrix=dist, weights=loc_den_w, max_filtration=max_edge_len)
    st = wcl.create_simplex_tree(max_dimension=uni_const.DIM)
    pers = st.persistence()
    return wcl, st, pers

def compute_persistence_DTMRips(points, max_edge_len):
    dtm_cl = DTMRipsComplex(points=points, k=2, max_filtration=max_edge_len)
    st = dtm_cl.create_simplex_tree(max_dimension=uni_const.DIM)
    pers = st.persistence()
    return dtm_cl, st, pers

# Define function to compute persistent homology for a set of points
def compute_persistence_Rips(points, max_edge_len):
    cl = gd.RipsComplex(points, max_edge_length=max_edge_len, sparse=max_edge_len/2.0)
    st = cl.create_simplex_tree(max_dimension=uni_const.DIM)
    # st.initialization_filtration()
    pers = st.persistence()
    return cl, st, pers
