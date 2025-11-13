import numpy as np

MAX_DATA_PER_LEAF = 3
MAX_QUADTREE_DEPTH = 10

# def point_in_triangle(x, y, triangle):
#   # This function checks if the point (x, y) is inside the given triangle.
#   p0, p1, p2 = triangle
#   detT = (p1[1] - p2[1]) * (p0[0] - p2[0]) + (p2[0] - p1[0]) * (p0[1] - p2[1])

#   if detT != 0.0:
#     alpha = ((p1[1] - p2[1]) * (x - p2[0]) + (p2[0] - p1[0]) * (y - p2[1])) / detT
#     beta = ((p2[1] - p0[1]) * (x - p2[0]) + (p0[0] - p2[0]) * (y - p2[1])) / detT
#     gamma = 1 - alpha - beta
#   else:
#     alpha = -1
#     beta = -1
#     gamma = -1

#   return alpha >= 0 and beta >= 0 and gamma >= 0

class QuadtreeNode:
    def __init__(self, bounds, depth=0):
        self.bounds = bounds
        self.data = [] # [k, [vertices of the triangle]]
        self.children = [None, None, None, None]  # Four child nodes
        self.depth = depth  # Depth of the node
 
def insert_data(node, data):
    triangle = data[1]
    x_coord = [vt[0] for vt in triangle]
    y_coord = [vt[1] for vt in triangle]
    min_x, max_x = min(x_coord), max(x_coord)
    min_y, max_y = min(y_coord), max(y_coord)

    if not is_leaf(node):
        # Check if the triangle's bounding box is entirely within a child node's bounds
        for child in node.children:
            if child is not None:
                child_bounds = child.bounds
                if (min_x >= child_bounds[0][0] and max_x <= child_bounds[1][0] and
                    min_y >= child_bounds[0][1] and max_y <= child_bounds[1][1]):
                    insert_data(child, data)
    else:
        node.data.append(data)
        if len(node.data) > MAX_DATA_PER_LEAF and node.depth < MAX_QUADTREE_DEPTH:
            # Split the leaf node if the maximum data per leaf is exceeded and the depth is below the limit
            split_node(node)

def split_node(node):
    x0, y0 = node.bounds[0]
    x1, y1 = node.bounds[1]
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2

    # Create child nodes
    node.children[0] = QuadtreeNode(bounds=[(x0, y0), (xm, ym)], depth=node.depth + 1)
    node.children[1] = QuadtreeNode(bounds=[(xm, y0), (x1, ym)], depth=node.depth + 1)
    node.children[2] = QuadtreeNode(bounds=[(x0, ym), (xm, y1)], depth=node.depth + 1)
    node.children[3] = QuadtreeNode(bounds=[(xm, ym), (x1, y1)], depth=node.depth + 1)

    # Re-insert data from the parent node into child nodes
    data = node.data
    node.data = []  # Clear data from the parent node
    for elem in data:
        insert_data(node, elem)

def is_leaf(node):
    return all(child is None for child in node.children)

# Check the number of data in each final (leaf) node
def count_data_in_leaf_nodes(node):
		if is_leaf(node):
				return len(node.data)
		else:
				return sum(count_data_in_leaf_nodes(child) for child in node.children if child is not None)
            
# Modify the search_nodes_containing_point function to return data as well
def search_nodes_containing_point(node, point, result=None):
    if result is None:
        result = []  # Initialize the result list

    # Check if the point is within the bounds of the current node
    if node.bounds[0][0] <= point[0] <= node.bounds[1][0] and node.bounds[0][1] <= point[1] <= node.bounds[1][1]:
        result.append((node, node.data))  # Include the node and its data in the result

    # Recursively search child nodes
    if not is_leaf(node):
        for child in node.children:
            if child is not None:
                search_nodes_containing_point(child, point, result)

    return result

# Perform a depth-first search to find the deepest node
def find_deepest_node(node, depth=0, deepest_node=None):
    if is_leaf(node):
        if deepest_node is None or depth > deepest_node.depth:
            deepest_node = node
    elif not is_leaf(node):
        for child in node.children:
            if child is not None:
                deepest_node = find_deepest_node(child, depth + 1, deepest_node)
    return deepest_node

# Perform a depth-first search to find the deepest node and check if it has any triangles
def find_deepest_node_empty(node, point, depth=0):
    if is_leaf(node):
        if len(node.data) == 0:
            return node, True
        else:
            return node, False
    else:
        for child in node.children:
            if child is not None and point_in_bounds(point, child.bounds):
                deepest_node, is_empty = find_deepest_node_empty(child, point, depth + 1)
                if is_empty:
                    return deepest_node, is_empty
        return node, False  # Default to the current node

# Check if a point is within the bounds of a node
def point_in_bounds(point, bounds):
    return bounds[0][0] <= point[0] <= bounds[1][0] and bounds[0][1] <= point[1] <= bounds[1][1]

# Function to print all triangles in a node
def print_data_in_node(node):
    if is_leaf(node):
        for k, tri in node.data:
            print("index",k)
            print("     ",tri)
    else:
        for child in node.children:
            if child is not None:
                print_data_in_node(child)


