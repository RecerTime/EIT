a_bottom = 5; b_bottom = 4.25; %bottom ellipse semi-major axis, semi-minor axis
a_top = 3; b_top = 2.25; %top ellipse semi-major axis, semi-minor axis
z_top = 20;  %height of top ellipse
maxh = 0.5; %approximate maximum global tetrahedron size
elec_maxh = 0.1; %approximate maximum local tetrahedron size at electrodes
elec_sphere_radius = 1.0; %region around each electrode center to refine, needs to be >= elec_radius
N = 256; %number of points around each ellipse
%% build surface
theta = (0:N-1)' * 2*pi/N; %create two elliptical contours
bottom = [a_bottom*cos(theta), b_bottom*sin(theta), zeros(N,1)];
top = [a_top*cos(theta), b_top*sin(theta), z_top*ones(N,1)];

vertices = [bottom; top]; %combine vertices
faces = []; %create triangular faces

for k = 2:N-1 %bottom cap, connecting consequtive triplets along the contour
    faces(end+1,:) = [1, k+1, k];
end
for k = 2:N-1 %top cap
    faces(end+1,:) = [N+1, N+k, N+k+1];
end
for k = 1:N %lateral surface, connecting pairs of corresponding doublets on the top and bottom contour to create rectangles, split each into 2 triangles
    k_next = mod(k,N) + 1;
    b1 = k;
    b2 = k_next;
    t1 = N + k;
    t2 = N + k_next;
    faces(end+1,:) = [b1, b2, t2];
    faces(end+1,:) = [b1, t2, t1];
end

surface_model.vertices = vertices; %create the EIDORS surface model
surface_model.faces = faces;

%% compute electrode centers analytically
z_ring_positions = linspace(5, z_top-5, 4);
elec_centers = [];
for z = z_ring_positions
    frac = z / z_top;
    a_z = a_bottom + frac*(a_top - a_bottom);
    b_z = b_bottom + frac*(b_top - b_bottom);
    elec_angles = even_arc_theta(a_z, b_z, 16); %# of electrodes/row is set here
    for th = elec_angles
        elec_centers(end+1,:) = [a_z*cos(th), b_z*sin(th), z]; %append the 3D coordinates of each electrode center
    end
end
n_elecs = size(elec_centers, 1); %64

%% build MSZSPHERE argument list; one per electrode, then mesh with global size + local refinements
msz_args = {};
for i = 1:n_elecs
    msz_args = [msz_args, {'MSZSPHERE', [elec_centers(i,:), elec_sphere_radius, elec_maxh]}]; %5-element vector of arguments (x, y, z, refinement radius, elec_maxh) for local electrode mesh refinement
end

fmdl = ng_stl2tet(surface_model, 'moderate', 'MSZBRICK', [-a_bottom, a_bottom, -b_bottom, b_bottom, 0, z_top, maxh], msz_args{:}); %tetrahedralize with Netgen

%% assign electrode nodes using now-refined boundary
elec_radius = 0.4; %"capture radius" for nearby boundary nodes, set to physical electrode size
z_contact = 0.01; %contact impedance (placeholder for now)
bdry_nodes_idx = unique(fmdl.boundary(:));
bdry_xyz = fmdl.nodes(bdry_nodes_idx, :); %find all boundary nodes of the tet mesh

for i = 1:n_elecs
    dists = sqrt(sum((bdry_xyz - elec_centers(i,:)).^2, 2)); %distance of every boundary node to electrode center
    sel = bdry_nodes_idx(dists < elec_radius); %select nearby boundary nodes as the electrode contact path
    fprintf('electrode %d: %d nodes selected\n', i, numel(sel));
    if isempty(sel)
        error('no boundary nodes found near electrode location; increase elec_radius');
    end
    fmdl.electrode(i).nodes = sel(:)';
    fmdl.electrode(i).z_contact = z_contact;
end

%% overlap check
overlap_found = false;
for i = 1:n_elecs
    for j = i+1:n_elecs
        shared = intersect(fmdl.electrode(i).nodes, fmdl.electrode(j).nodes);
        if ~isempty(shared)
            fprintf('electrodes %d and %d share %d node(s)\n', i, j, numel(shared));
            overlap_found = true;
        end
    end
end
if overlap_found
    error('electrode node overlap detected; reduce elec_radius (or potentially elec_sphere_radius) before proceeding');
end
%%
figure; %display
show_fem(fmdl, [0,0,0]);
axis image;
view(3);
%%
function theta_even = even_arc_theta(a, b, n) %returns n theta values giving approximately equal arc-lengths
    theta_fine = linspace(0, 2*pi, 10001);

    dx = -a*sin(theta_fine);
    dy = b*cos(theta_fine);
    ds_dtheta = sqrt(dx.^2 + dy.^2); %ds/dtheta; the rate at which arc length changes with angle

    s = cumtrapz(theta_fine, ds_dtheta); %numerical integration to give cumulative arc-length

    theta_even = interp1(s, theta_fine, linspace(0, s(end), n+1));
    theta_even(end) = [];
end


%första och sista elektroderna ligger en halv båglängd från semi major och
%minor?