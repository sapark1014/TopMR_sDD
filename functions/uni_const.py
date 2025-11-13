import math
import re
import os

SZ_X = 1.0
SZ_Y = 1.0
SZ_BIN = 50
CELL_DIAMETER = 25  
LENGTH_LIMIT = 2 * CELL_DIAMETER
TRI_SIDE_LENGTH_LIMIT = LENGTH_LIMIT*math.sqrt(2.0)
WEIGHTED = False
SAVE_PERSIST_BAR = True
SAVE_PERSIST_DIAG = True
SAVE_SIMCPLX_FIG = True
SAVE_MASK = True
SAVE_DIST_FIG = True
SAVE_DIST_PT_FIG = True
SAVE_DENSITY_MAP = True
DEBUG_MODE = False
FONT_TITLE = {'family': 'serif', 'color':  'darkred', 'weight': 'normal', 'size': 12}
FONT_AXIS = {'family': 'serif', 'color':  'black', 'weight': 'normal', 'size': 12}
FONT_LEGEND = {'family': 'serif', 'size': 6}

NUM_PT_PP = {}
PosMAXX_VAL_PP = {}
NegMAXX_VAL_PP = {}
MAXY_VAL_PP = {}
G_MAXX_POS_VAL = 2079.0640287641277
G_MAXX_NEG_VAL = 265.1324059643028
G_MAXY_VAL = 0.001909142954454963
G_PTS_DATA = {}
SMALL_LEN_FEATURE = 1e-6

LABEL_COLOR = {\
  "Tumor": "red", \
  "Tcell": "blue", \
  } 

LABEL_MAPPER = {\
  #T-cell naive
  "Tumor": "Tumor", \
  #T-cell active
  "Tcell": "Tcell", \
  }

def set_cell_diameter(diameter):
    """
    Update cell diameter and dependent parameters
    
    Args:
        diameter: Cell diameter in pixels
    """
    global CELL_DIAMETER, LENGTH_LIMIT, TRI_SIDE_LENGTH_LIMIT
    CELL_DIAMETER = diameter
    LENGTH_LIMIT = 2 * CELL_DIAMETER
    TRI_SIDE_LENGTH_LIMIT = LENGTH_LIMIT * math.sqrt(2.0)

def label_check(label1, label2=''):
  # if(label1 == "Other" or label2 == "Other" or
  #   label1 == "Other PDL1+" or label2 == "Other PDL1+" or
  #   label1 == "Unknown" or label2 == "Unknown" or label1 == label2 or
  #   label1 == "PAX5+PDL1-" or label1 == "PAX5+PDL1+"):
  if(label1 == "Tumor"):
    return True
  else:
    return False
  
def select_label_color(label):
  
  default_color = 'black'
  if label in LABEL_COLOR:
    color = LABEL_COLOR[label]
  else:
    color = default_color

  return color


def compute_top_res(points):
  global TOP_RES
  global THR_EP
  global MUL_FAC_TOP_RES
  global DIM
  global LABEL_COLOR
  global FONT_TITLE
  global FONT_AXIS
  global DIR_PATH
  # global DIR_PATH_test
  global DS
  global SCALE_FACTOR
  global MAX_VALUE


  # Compute the universal constant here
  num_pts = len(points)
  print('Computing topological parameters...')
  TOP_RES = math.sqrt(SZ_X*SZ_Y/float(num_pts))
  MUL_FAC_TOP_RES = 3
  DIM = 2
 
  
  # Threshold_ep can capture three times larger than topological resolution
  THR_EP = float(MUL_FAC_TOP_RES)*float(TOP_RES)

def check_betti(persistence, max_len):
  betti_0 = 0
  betti_1 = 0
  for pers in persistence:
    if pers[0] == 0:
      interval = pers[1]
      if(interval[0] <= max_len and max_len <= interval[1]):
        betti_0 += 1
    if pers[0] == 1:
      interval = pers[1]
      if(interval[0] <= max_len and max_len <= interval[1]):
        betti_1 += 1

  return [betti_0, betti_1]

def read_feature(feature, path, name):
    current_key = None
    current_item = None
    first_key = None
    reading_block = False

    filename = os.path.join(path, name)

    pattern = r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"

    with open(filename, 'r') as file:
        for line in file:
            line = line.strip()
            if not line:
                continue

            # Match lines like: ('Tcell', 'ptx')
            key_match = re.match(r"\('([^']+)',\s*'([^']*)'\)", line)
            if key_match:
                # Save previous block before starting new one
                if current_key is not None and current_item is not None and first_key is not None:
                    key = (first_key, current_key[0], current_key[1])
                    feature[key] = current_item
    
                current_key = key_match.groups()

                # Set first_key (e.g. 'Tumor') once from the first tuple's first element
                if first_key is None:
                    first_key = current_key[0]

                current_item = None
                continue

            # Start of a vector
            if line.startswith('['):
                reading_block = True
                current_item = [float(x) for x in re.findall(pattern, line)]
                continue

            # Continuation of vector
            if reading_block:
                current_item.extend([float(x) for x in re.findall(pattern, line)])
                if ']' in line:
                    reading_block = False
                continue

            # Single scalar value
            if re.match(r"^[-+]?\d+(\.\d+)?$", line):
                current_item = float(line)
                if current_key and current_key[1] == 'bins':
                    SZ_BIN = current_item
                continue

    # Final save
    if current_key is not None and current_item is not None and first_key is not None:
        key = (first_key, current_key[0], current_key[1])
        feature[key] = current_item
       