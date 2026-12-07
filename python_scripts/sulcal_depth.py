"""
Parameters:
---------
   pial surface mesh: {h}.pial.ply
   alpha surface mesh: {h}.alpha.ply
   
Returns:
-------
   major sulcal depth: {h}.sulc.asc
   shrunken sulcal depth: {h}.sulc.shrink.asc, relative to the alpha surface moved shrink_mm (7 mm by
   default) toward its centre
"""

def sulcal_depth(subjects_dir, subject, hemi, shrink_mm=7.0):
    import numpy as np
    from scipy.spatial import KDTree
    import pyvista as pv
    import os
    
    mesh_pial = '{h}.pial.ply'.format(h=hemi)
    mesh_alpha = '{h}.alpha.ply'.format(h=hemi)
    
    # Fixed path
    mesh_pial = os.path.join(subjects_dir, 'surf', mesh_pial)
    mesh_alpha = os.path.join(subjects_dir, 'surf', mesh_alpha)
    
    pial_points = np.asarray(pv.read(mesh_pial).points, dtype=float)
    alpha_points = np.asarray(pv.read(mesh_alpha).points, dtype=float)
    
    s, _ = KDTree(alpha_points).query(pial_points) # distance from each pial point to the nearest alpha mesh point
    
    # Fixed path
    sulc = os.path.join(subjects_dir, 'surf', '{h}.sulc.asc'.format(h=hemi))
    
    indices = np.array(range(len(s)))
    columns = np.column_stack([pial_points, s])
    
    np.savetxt(sulc, indices, fmt='%03d', delimiter=' ') 
    
    with open(sulc, 'r') as f:
        lines = f.read().splitlines()
    with open(sulc, 'w') as f: 
        for i in range(len(columns)):
            f.write('\n'.join([lines[i] + ' ' + '%10.6f' % (columns[i, 0]) + ' ' + '%10.6f' % (columns[i, 1])
                             + ' ' + '%10.6f' % (columns[i, 2]) + ' ' + '%10.6f' % (columns[i, 3])]) + '\n')    
    
    """ Calculate sulcal depth for the alpha surface mesh shrunken by shrink_mm toward its center
    First, center each mesh on its own vertex centroid"""
    alpha_centered = alpha_points - alpha_points.mean(axis=0)
    pial_centered = pial_points - pial_points.mean(axis=0)
    
    magnitude = np.linalg.norm(alpha_centered, axis=1) # how far each vertex is from center
    # 7mm (the default) is chosen so that roughly half of the adult vertices are outside the midcortical surface and half are inside
    offset = (magnitude - shrink_mm)/magnitude # relative offset from the shrink_mm sphere, positive if outside sphere
    alpha_shrunk = alpha_centered * offset[:, np.newaxis]
    
    s_shrink, index = KDTree(alpha_shrunk).query(pial_centered)
    
    # checks if shrunken alpha layer is further from origin than pial layer
    inside = np.linalg.norm(pial_centered, axis=1) < np.linalg.norm(alpha_shrunk[index], axis=1)
    s_shrink[inside] = -s_shrink[inside] # flips sign on distance (indicates pial point is inside alpha surface)
    
    # Fixed path
    sulc = os.path.join(subjects_dir, 'surf', '{h}.sulc.shrink.asc'.format(h=hemi))
    
    indices = np.array(range(len(s_shrink)))
    columns = np.column_stack([pial_points, -s_shrink])
    
    np.savetxt(sulc, indices, fmt='%03d', delimiter=' ') 
    
    with open(sulc, 'r') as f:
        lines = f.read().splitlines()
    with open(sulc, 'w') as f: 
        for i in range(len(columns)):
            f.write('\n'.join([lines[i] + ' ' + '%10.6f' % (columns[i, 0]) + ' ' + '%10.6f' % (columns[i, 1])
                             + ' ' + '%10.6f' % (columns[i, 2]) + ' ' + '%10.6f' % (columns[i, 3])]) + '\n')    
        
    return