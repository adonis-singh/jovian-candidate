"""Fixed-position test on the aligned CFHT stamps. The fit uses only the 16 MPC positions."""

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates


def mad(im):
    return float(1.4826 * np.median(abs(im - np.median(im))))


def filtered(stamp, xy, flip, subtract):
    # Background-subtracted pixels outside the active CCD are marked NaN.
    # After sky subtraction their expected residual is zero. Do not use the
    # edge as a control region.
    data = np.nan_to_num(stamp)
    sm = gaussian_filter(data, 2.3)
    if subtract:
        sm -= gaussian_filter(data, 7)
    dx, dy = xy - np.rint(xy)
    v = np.arange(-90, 91) * (-1 if flip else 1)
    image = map_coordinates(
        sm, np.broadcast_arrays(100 + v[:, None] + dy, 90 + v[None, :] + dx), order=3
    )
    box = image[:, 80:101]
    return (image - np.median(box)) / mad(box)


def stack(images):
    avg = images.mean(axis=0)
    return (avg - np.median(avg[:, 80:101])) / mad(avg[:, 80:101])


def score(image):
    mask = image[:, 80:101]
    control = np.r_[mask[:78], mask[103:]]
    return {
        "at_prediction": float(image[90, 90]),
        "largest_off_track": float(control.max()),
    }
