import numpy as np
from scipy.interpolate import interp1d


def find_ks(a_b_ratio, edge_type="hinged", kind="cubic", clamp_to_range=True):
    x_clamped = np.array([1.0, 1.3, 2.0, 2.25, 3.0, 4.0, 5.0], dtype=float)
    y_clamped = np.array([15.0, 12.0, 10.3, 10.0, 9.8, 9.6, 9.6], dtype=float)

    x_hinged = np.array([1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0], dtype=float)
    y_hinged = np.array([9.6, 7.0, 6.3, 6.0, 5.75, 5.6, 5.4], dtype=float)

    if edge_type == "clamped":
        x_pts, y_pts = x_clamped, y_clamped
    elif edge_type == "hinged":
        x_pts, y_pts = x_hinged, y_hinged
    else:
        raise ValueError(f"Unknown edge_type '{edge_type}'. Use 'clamped' or 'hinged'.")

    interp_func = interp1d(
        x_pts,
        y_pts,
        kind=kind,
        bounds_error=False,
        fill_value="extrapolate",
    )

    x_min, x_max = x_pts[0], x_pts[-1]
    y_at_min, y_at_max = y_pts[0], y_pts[-1]

    
    ar = np.asarray(a_b_ratio, dtype=float)
    result = np.asarray(interp_func(ar), dtype=float)

    if clamp_to_range:
        result = np.where(ar <= x_min, y_at_min, result)
        result = np.where(ar >= x_max, y_at_max, result)

    # Return a scalar float if a scalar input was passed
    if np.ndim(a_b_ratio) == 0:
        return float(result)
    return result

def find_kc(a_b_ratio, loading_edge_type="hinged", kind="cubic", clamp_to_range=True):
    # for the skin it will always be clamped at both sides since stringers are attatched in corners

    x_clamped = np.array([0.75, 0.8, 1.0, 1.2, 2, 3, 4, 5], dtype=float)
    y_clamped = np.array([14.0, 12.0, 10.3, 10, 8, 7.5, 7.4, 7.4], dtype=float)

    x_hinged = np.array([0.9, 1, 1.45, 2, 3, 4, 5], dtype=float)
    y_hinged = np.array([8, 7.5, 7.1, 7, 7.1, 7.05, 7.05], dtype=float)

    if loading_edge_type == "clamped":
        x_pts, y_pts = x_clamped, y_clamped
        kind = "cubic"
    elif loading_edge_type == "hinged":
        x_pts, y_pts = x_hinged, y_hinged
        kind = "cubic"
    else:
        raise ValueError(f"Unknown edge_type '{loading_edge_type}'. Use 'clamped' or 'hinged'.")

    interp_func = interp1d(
        x_pts,
        y_pts,
        kind=kind,
        bounds_error=False,
        fill_value="extrapolate",
    )

    x_min, x_max = x_pts[0], x_pts[-1]
    y_at_min, y_at_max = y_pts[0], y_pts[-1]
    
    ar = np.asarray(a_b_ratio, dtype=float)
    result = np.asarray(interp_func(ar), dtype=float)

    if clamp_to_range:
        result = np.where(ar <= x_min, y_at_min, result)
        result = np.where(ar >= x_max, y_at_max, result)

    if np.ndim(a_b_ratio) == 0:
        return float(result)
    return result


def skin_buckling(E, length, width, t, v, loading_edge_type="clamped"):
    k_c = find_kc(width/length, loading_edge_type)
    return (np.pi**2 * k_c * E)/(12 * (1 - v**2)) * (t/width)**2

def shear_buckling(E, length, width, t, v, edge_type="clamped"):
    k_s = find_ks(width/length, edge_type)
    return (np.pi**2 * k_s * E)/(12 * (1 - v**2)) * (t/width)**2

def column_buckling(E, L, A, I, k=1):
    return (k * np.pi**2 * E * I)/(L**2 * A)