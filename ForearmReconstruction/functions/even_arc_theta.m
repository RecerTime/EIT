function theta_even = even_arc_theta(a, b, n, offset)
% EVEN_ARC_THETA Compute angles for equidistant arc-length distribution on an ellipse.
%
% Usage:
%   theta_even = even_arc_theta(a, b, n)
%   theta_even = even_arc_theta(a, b, n, offset)
%
% Inputs:
%   a      - Semi-major axis (x-direction)
%   b      - Semi-minor axis (y-direction)
%   n      - Number of equispaced points around perimeter (e.g. 16)
%   offset - Optional offset flag or scalar fraction:
%            true (default): half-step offset ((0:n-1) + 0.5)*(S/n), exactly
%                            matching CAD / Electrodes.py and all_electrodes.csv.
%            false: starts at theta = 0, (0:n-1)*(S/n).
%            scalar in [0, 1): custom fractional offset.
%
% Output:
%   theta_even - 1 x n array of angles (radians) corresponding to equispaced
%                arc lengths along the ellipse perimeter.
%
% Algorithm:
%   ds/dtheta = sqrt((a*sin(theta))^2 + (b*cos(theta))^2)
%   s(theta) = \int_0^theta ds/dtheta dtheta
%   Interpolates target arc lengths to compute exact theta angles.

if nargin < 4 || isempty(offset)
    offset = true; % Default matches CAD / all_electrodes.csv
end

if islogical(offset)
    if offset
        frac_offset = 0.5;
    else
        frac_offset = 0.0;
    end
elseif isnumeric(offset)
    frac_offset = offset;
else
    frac_offset = 0.5;
end

% High-resolution numerical quadrature for arc length
num_samples = 20001;
theta_fine = linspace(0, 2*pi, num_samples);

% Arc length differential ds = sqrt((-a*sin(t))^2 + (b*cos(t))^2) dt
ds_dt = sqrt((a * sin(theta_fine)).^2 + (b * cos(theta_fine)).^2);
s_fine = cumtrapz(theta_fine, ds_dt);
total_perimeter = s_fine(end);

% Target arc lengths for n equispaced points
target_arcs = mod(((0:n-1) + frac_offset) * (total_perimeter / n), total_perimeter);

% Interpolate theta angles corresponding to target arc lengths
theta_even = interp1(s_fine, theta_fine, target_arcs, 'pchip');

end

