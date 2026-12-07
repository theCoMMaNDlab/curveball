"""
Find the neighbors of each vertex of the surface mesh and outputs to a text file. 

Parameters:
---------
     a,b,c,x,y,z: Outputs from the coord_nodes.py file
     subjects_dir, subject, hemi, surf: These are defined in the curveball.py file
     
Returns:
-------
    ndl: vertex neighbor information stored in a circular order for each vertex.
         Row length is equal to the total number of vertices.
         Column length is arbitrary (here it is assigned as 35) but must be higher
         than the maximum number of neighbor that any vertex might have.
         The data is saved to {h}.{s}.neighbor.asc file for each hemisphere and surface

         Each row holds the vertex, its one-ring, then the first two ring vertices again,
         padded with -1. Every ring runs counter-clockwise about the outward normal: it
         follows the face winding, after the whole face list is reversed if the signed
         volume of the surface is negative. A vertex whose ring does not close (boundary
         or non-manifold) is written as padding, and the curvature scripts skip it.

    nb: total number of neighbor for each vertex

    max_nb: Maximum number of neighbors that a vertex has in the mesh 
"""

def neighbor_info(a, b, c, x, y, z, subjects_dir, subject, hemi, surf='pial'):
    import numpy as np
    import os
    
    # Set an arbitrarily large value for max number of neighbor that a vertex can have
    max_nb = 35
    pad = -1  # not 0, which is a vertex index

    num_vertices = len(x)
    verts = np.column_stack([x, y, z]).astype(float)
    faces = np.column_stack([a, b, c]).astype(np.int64)
    surface = os.path.join(subjects_dir, 'surf', '{h}.{s}.asc'.format(h=hemi, s=surf))

    # On a consistently wound surface no directed edge appears in two triangles
    directed = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    _, counts = np.unique(directed[:, 0] * num_vertices + directed[:, 1], return_counts=True)
    n_repeated = int((counts > 1).sum())
    if n_repeated:
        raise ValueError(f"{surface}: face winding is not consistent ({n_repeated} directed edges "
                         f"appear in two triangles), so the one-rings cannot be oriented. "
                         f"Repair the surface and run again.")

    signed_volume = np.sum(verts[faces[:, 0]] * np.cross(verts[faces[:, 1]], verts[faces[:, 2]])) / 6
    if signed_volume < 0:
        faces = faces[:, [0, 2, 1]]
        print(f"  [neighbor_info] {surface}: negative signed volume, face winding reversed")

    # Each triangle (h, p, q) contributes the edge p -> q to the ring of h
    next_vertex = [dict() for _ in range(num_vertices)]
    first = np.full(num_vertices, pad, dtype=np.int64)
    n_triangles = np.zeros(num_vertices, dtype=np.int64)
    for f0, f1, f2 in faces:
        for h, p, q in ((f0, f1, f2), (f1, f2, f0), (f2, f0, f1)):
            if first[h] == pad:
                first[h] = p
            next_vertex[h][p] = q
            n_triangles[h] += 1

    ndl = np.full((num_vertices, max_nb), pad, dtype=np.int64)
    ndl[:, 0] = np.arange(num_vertices)
    n_open = 0
    n_pinch = 0
    for h in range(num_vertices):
        ring = []
        v = first[h]
        closed = False
        while v != pad and len(ring) <= max_nb - 3:
            ring.append(v)
            v = next_vertex[h].get(v, pad)
            if v == ring[0]:
                closed = True
                break
        if not closed or len(ring) < 3 or len(ring) + 3 > max_nb:
            n_open += 1
            continue
        if len(ring) < n_triangles[h]:
            n_pinch += 1
        m = len(ring)
        ndl[h, 1:m+1] = ring
        ndl[h, m+1:m+3] = ring[:2]

    if n_open:
        print(f"  [neighbor_info] {surface}: {n_open} vertices without a closed one-ring "
              f"(boundary or non-manifold), skipped by the curvature scripts")
    if n_pinch:
        print(f"  [neighbor_info] {surface}: {n_pinch} non-manifold vertices whose one-ring "
              f"covers only part of their triangles")

    connectivity = '{h}.{s}.neighbor.asc'.format(h=hemi, s=surf)
    save_file = os.path.join(subjects_dir, 'surf', connectivity)
    np.savetxt(save_file, ndl, fmt='%-4d', delimiter=' ')

    return ndl
