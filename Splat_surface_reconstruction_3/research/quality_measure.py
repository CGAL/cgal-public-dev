import numpy as np
import meshio
import pyvista as pv

def triangle_quality(triangle_area, edge_lengths):
    return 4 * np.sqrt(3) * triangle_area / np.sum(np.square(edge_lengths))

def get_quality_measure(mesh_io_data):
    points = mesh_io_data.points
    triangles = mesh_io_data.cells_dict["triangle"]
    qualities = []
    for tri in triangles:
        verts = points[tri]
        edge_lengths = [np.linalg.norm(verts[i] - verts[j]) for i in range(3) for j in range(i+1, 3)]
        s = np.sum(edge_lengths) / 2
        area = np.sqrt(s * np.prod([s - l for l in edge_lengths]))
        qualities.append(triangle_quality(area, edge_lengths))

    avg_quality = np.mean(qualities)

    rms_quality = 100 / avg_quality * np.sqrt(np.mean(np.square(qualities - avg_quality)))

    return qualities, avg_quality, rms_quality


def get_edge_lengths(mesh_io_data):
    pv_mesh = pv.from_meshio(mesh_io_data)

    edges = pv_mesh.extract_all_edges()

    edge_lengths = []
    for cell in edges.lines.reshape(-1, 3):
        p1 = edges.points[cell[1]]
        p2 = edges.points[cell[2]]
        edge_lengths.append(np.linalg.norm(p2 - p1))

    avg_edge_length = np.mean(edge_lengths)

    min_edge_length = np.min(edge_lengths)

    rms_edge_length_deviation = np.sqrt(np.mean(np.square(edge_lengths - min_edge_length)))

    return edge_lengths, avg_edge_length, rms_edge_length_deviation


triangle_grid = None
min_coords = None
grid_size = None
grid_shape = None

def build_triangle_grid(mesh_io_data, grid_size_requested):
    global triangle_grid, min_coords, grid_size, grid_shape
    grid_size = grid_size_requested

    points = mesh_io_data.points
    triangles = mesh_io_data.cells_dict["triangle"]

    min_coords = np.min(points, axis=0)
    max_coords = np.max(points, axis=0)

    grid_shape = np.ceil((max_coords - min_coords) / grid_size).astype(int)
    triangle_grid = {}

    for i, tri in enumerate(triangles):
        verts = points[tri]
        tri_min = np.min(verts, axis=0)
        tri_max = np.max(verts, axis=0)

        min_idx = np.floor((tri_min - min_coords) / grid_size).astype(int)
        max_idx = np.floor((tri_max - min_coords) / grid_size).astype(int)

        for ix in range(min_idx[0], max_idx[0] + 1):
            for iy in range(min_idx[1], max_idx[1] + 1):
                for iz in range(min_idx[2], max_idx[2] + 1):
                    key = (ix, iy, iz)
                    if key not in triangle_grid:
                        triangle_grid[key] = []
                    triangle_grid[key].append(i)

def get_triangles_in_cell_from_point(point):
    global triangle_grid, min_coords, grid_size
    cell_idx = np.floor((point - min_coords) / grid_size).astype(int)
    key = tuple(cell_idx)
    if key in triangle_grid:
        return triangle_grid[key]
    return []

def get_min_distance_to_mesh(point, mesh_io_data):
    triangle_indices = get_triangles_in_cell_from_point(point)

    if not triangle_indices:
        return None

    points = mesh_io_data.points
    triangles = mesh_io_data.cells_dict["triangle"]

    min_distance = float("inf")
    for idx in triangle_indices:
        tri_verts = points[triangles[idx]]
        for i in range(3):
            for j in range(i+1, 3):
                edge_vec = tri_verts[j] - tri_verts[i]
                t = np.dot(point - tri_verts[i], edge_vec) / np.dot(edge_vec, edge_vec)
                t = np.clip(t, 0, 1)
                closest_point = tri_verts[i] + t * edge_vec
                dist = np.linalg.norm(point - closest_point)
                if dist < min_distance:
                    min_distance = dist

    return min_distance

def get_distance_quality(points, mesh_io_data):
    build_triangle_grid(mesh_io_data, grid_size_requested=1.0)
    distances = []
    for point in points:
        dist = get_min_distance_to_mesh(point, mesh_io_data)
        if dist is not None:
            distances.append(dist)
    if not distances:
        return None
    distances = np.array(distances)
    avg_distance = np.mean(distances)
    max_distance = np.max(distances)
    rms_distance = 100 / avg_distance * np.sqrt(np.mean(np.square(distances - avg_distance)))
    return distances, avg_distance, max_distance, rms_distance


    