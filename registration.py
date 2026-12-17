# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""N-localizer registration for the CISC 330 simulation. All coordinates in mm."""
import numpy as np

# Each row lists the intersection with rod 1, diagonal rod 2 and rod 3.
MRI = np.array([[[60,116.77,0],[-20.28,116.77,0],[-60,116.77,0]],
                [[95,60.93,0],[95,0,0],[95,-60.93,0]],
                [[-95,60.93,0],[-95,0,0],[-95,-60.93,0]]])
# Diagonals ordered from the vertical rod 1 side to the rod 3 side.
DIAGONALS = np.array([[[60,115,60],[-60,115,-60]],
                      [[95,60,-60],[95,-60,60]],
                      [[-95,60,-60],[-95,-60,60]]],float)


def transform(T, points, directions=False):
    rotated = np.asarray(points) @ T[:3,:3].T
    return rotated if directions else rotated + T[:3,3]


def register(mri, diagonals=DIAGONALS):
    """Estimate GK to MRI by matching the three diagonal intersections."""
    a, b, c = np.asarray(mri, float).transpose(1,0,2)
    span = c-a
    length2 = np.sum(span**2, axis=1)
    if np.any(length2 < 1e-12):
        raise ValueError('Coincident outer fiducials')
    fraction = np.sum((b-a)*span,axis=1)/length2
    if np.any((fraction < 0) | (fraction > 1)):
        raise ValueError('Diagonal outside localizer')
    start, end = np.asarray(diagonals).transpose(1,0,2)
    g = start + fraction[:,None]*(end-start)
    gc, bc = g.mean(0), b.mean(0)
    cov = (g-gc).T @ (b-bc)
    if np.linalg.matrix_rank(cov) < 2:
        raise ValueError('Three noncollinear intersections required')
    u, _, vt = np.linalg.svd(cov)
    # Exclude reflections when matching planar landmarks.
    R = vt.T @ np.diag([1,1,np.sign(np.linalg.det(vt.T @ u.T))]) @ u.T
    T = np.eye(4)
    T[:3,:3], T[:3,3] = R, bc-R@gc
    return T


def predict(T, diagonals=DIAGONALS, slice_z=0.):
    """Intersect the transformed finite rods with the specified MRI slice."""
    d = np.asarray(diagonals, float)
    rods = np.stack([d[:,0],d[:,0],d[:,1]],axis=1)
    ends = rods.copy()
    ends[:,1] = d[:,1]
    ends[:,[0,2],2] = d[:,[1,0],2]
    p = transform(T,rods)
    v = transform(T,ends)-p
    if np.any(abs(v[:,:,2]) < 1e-10):
        raise ValueError('Rod parallel to slice')
    s = (slice_z-p[:,:,2])/v[:,:,2]
    if np.any((s < 0) | (s > 1)):
        raise ValueError('Slice misses a rod')
    return p+s[:,:,None]*v


if __name__ == '__main__':
    T = register(MRI)
    print(T)
    print('X angle (deg)',np.degrees(np.arctan2(T[2,1],T[2,2])))
    errors = np.linalg.norm(predict(T)-MRI,axis=-1)
    print('Residuals (mm) by A, R, L',errors)
    print('RMS and maximum (mm)',np.sqrt(np.mean(errors**2)),errors.max())
