import numpy as np
import ezdxf

DELIMITER = ";"  # Change if needed
pts = np.loadtxt("NASA_SC(2)-0612.csv", delimiter=DELIMITER)

# Use X and the non-zero vertical column (column 1 if 2D, column 2 if X,0,Z)
y_col = 2 if pts.shape[1] == 3 and np.allclose(pts[:, 1], 0) else 1
xy = pts[:, [0, y_col]]

doc = ezdxf.new("R2010")
msp = doc.modelspace()
msp.add_spline(xy.tolist())
doc.saveas("NASA_SC(2)-0612.dxf")