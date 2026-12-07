"""
Parameters:
---------
subjects directory, subject name, hemi (should be defined in the main script curveball.py)

reads {h}.pial.ply and {h}.white.ply (outputs from mesh_pial_white.py scrips) files to
calculate the cortical thickness for each hemisphere. 

Returns: 
--------
{h}.thickness.asc (at the pial vertices) and {h}.white.thickness.asc (at the white vertices) for each hemisphere

With compute_paired=True, also {h}.pial.thickness.paired.asc and {h}.white.thickness.paired.asc: the
distance between the pial and white vertices of the same index. That is only meaningful when the two
surfaces share vertex indexing, as FreeSurfer surfaces do without decimation (recipe 'none'), so it is
written only if the vertex counts are equal and at least 5% of pial vertices have the white vertex of
the same index as their nearest white vertex. Otherwise it is skipped with a message.
"""

def cort_thick(subjects_dir, subject, hemi, compute_paired=False):
    import numpy as np
    from scipy.spatial import KDTree
    import pyvista as pv
    import os
        
    mesh_pial = '{h}.pial.ply'.format(h=hemi)
    mesh_white = '{h}.white.ply'.format(h=hemi)
    
    # Fixed path
    mesh_pial = os.path.join(subjects_dir, 'surf', mesh_pial)
    mesh_white = os.path.join(subjects_dir, 'surf', mesh_white)
    
    mesh_pial = pv.read(mesh_pial)
    mesh_white = pv.read(mesh_white)
    
    pial_points = mesh_pial.points # array of the 3D vertex coordinates      
    white_points = mesh_white.points  
    
    # pial
    tree = KDTree(white_points) # creates data structure for nearest-neighbor queries
    t1, idx1 = tree.query(pial_points) # array of euclidean distances from each pial point to nearest white point, index of each white point
    
    # white
    tree2 = KDTree(pial_points)
    t2, idx2 = tree2.query(white_points)
    
    # Cortical thickness for pial surface
    t_ave = np.zeros(len(t1))
    for i in range(len(t1)):
        # average distance between nearest pial and white point for each white point index
        t_ave[i] = (t1[i] + t2[idx1[i]])/2
    
    # Cortical thickness for white surface
    t_ave_white = np.zeros(len(t2))
    for i in range(len(t2)):
        t_ave_white[i] = (t2[i] + t1[idx2[i]])/2
    
    outputs = [('{h}.thickness.asc', mesh_pial.points, t_ave),
               ('{h}.white.thickness.asc', mesh_white.points, t_ave_white)]
    
    if compute_paired:
        if len(pial_points) != len(white_points):
            print(f"  [cort_thick] {hemi}: paired thickness skipped, pial has {len(pial_points)} vertices "
                  f"and white has {len(white_points)}")
        else:
            # about 1/N if the indexing of the two surfaces is unrelated
            same_index = np.mean(idx1 == np.arange(len(pial_points)))
            if same_index < 0.05:
                print(f"  [cort_thick] {hemi}: paired thickness skipped, only {same_index:.1%} of pial vertices "
                      f"have the same-index white vertex as their nearest, so the indexing does not correspond")
            else:
                paired = np.linalg.norm(np.asarray(pial_points) - np.asarray(white_points), axis=1)
                outputs += [('{h}.pial.thickness.paired.asc', mesh_pial.points, paired),
                            ('{h}.white.thickness.paired.asc', mesh_white.points, paired)]
    
    for name, points, values in outputs:
        # Fixed path
        thick = os.path.join(subjects_dir, 'surf', name.format(h=hemi))
        
        indices = np.array(range(len(values)))
        columns = np.column_stack([points, values])
        
        np.savetxt(thick, indices, fmt='%03d', delimiter=' ') 
        
        with open(thick, 'r') as f:
            lines = f.read().splitlines()
        with open(thick, 'w') as f: 
            for i in range(len(columns)):
                f.write('\n'.join([lines[i] + ' ' + '%10.6f' % (columns[i, 0]) + ' ' + '%10.6f' % (columns[i, 1])
                                 + ' ' + '%10.6f' % (columns[i, 2]) + ' ' + '%10.6f' % (columns[i, 3])]) + '\n') 

    return