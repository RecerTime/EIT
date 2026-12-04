function props = forearm_tissue_dispersion(f, tissue_type, varargin)
% FOREARM_TISSUE_DISPERSION Frequency-dependent complex admittivity for biological tissues.
%
% Computes the complex admittivity:
%   gamma(f) = sigma(f) + 1j * omega * eps(f)
% using the 4-pole Cole-Cole biological dispersion formulation (Gabriel et al. 1996)
% and empirical bioimpedance models for human skeletal muscle and cortical bone.
%
% Usage:
%   props = forearm_tissue_dispersion(f, tissue_type)
%   props = forearm_tissue_dispersion(f, tissue_type, opts)
%
% Inputs:
%   f           - Frequency in Hz (scalar or vector, e.g. [10, 100, 1000, 10000])
%   tissue_type - 'muscle' (or 'flesh', 'background') | 'bone' (or 'cortical_bone')
%   opts        - (Optional) Struct with fields:
%                   .model: 'calibrated' (default, matched to forearm 0.12/0.01 S/m)
%                           or 'gabriel_standard' (original Gabriel 1996 values)
%                   .sigma_dc: custom DC/low-freq conductivity (optional override)
%
% Output Struct (props):
%   .f           - Frequency vector [Hz]
%   .omega       - Angular frequency [rad/s]
%   .gamma       - Complex admittivity [S/m] (sigma + 1j * omega * eps)
%   .sigma       - Real electrical conductivity [S/m]
%   .eps_r       - Relative dielectric permittivity (dimensionless)
%   .eps_abs     - Absolute dielectric permittivity [F/m]
%   .phase_deg   - Admittivity phase angle [degrees]
%   .loss_tangent- Loss tangent = sigma / (omega * eps)

if nargin < 1 || isempty(f)
    f = [10; 100; 1000; 10000];
end
f = f(:); % ensure column vector
omega = 2 * pi * f;
eps0 = 8.854187817e-12; % vacuum permittivity [F/m]

opts = struct();
if nargin >= 3 && isstruct(varargin{1})
    opts = varargin{1};
end
model = 'calibrated';
if isfield(opts, 'model') && ~isempty(opts.model)
    model = lower(opts.model);
end

tissue = lower(strtrim(tissue_type));

switch tissue
    case {'muscle', 'flesh', 'background'}
        % Gabriel 1996 4-term Cole-Cole parameters for skeletal muscle (ordered low-to-high freq)
        ef = 4.0;
        delta_eps = [2.5e7, 1.2e6, 7.0e3, 50];
        tau       = [2.274e-3, 318.31e-6, 353.68e-9, 7.234e-12]; % seconds
        alpha     = [0.10,  0.10,  0.10,   0.10];
        if strcmp(model, 'calibrated')
            sig_i = 0.120; % Calibrated to match forearm background baseline
        else
            sig_i = 0.200; % Standard Gabriel 1996
        end

    case {'bone', 'cortical_bone', 'radius', 'ulna'}
        % Gabriel 1996 4-term Cole-Cole parameters for cortical bone (ordered low-to-high freq)
        ef = 2.5;
        delta_eps = [1.0e5, 5.0e3, 180, 10];
        tau       = [15.92e-3, 159.15e-6, 79.58e-9, 13.28e-12]; % seconds
        alpha     = [0.20,  0.20,  0.20,   0.00];
        if strcmp(model, 'calibrated')
            sig_i = 0.010; % Calibrated to match forearm cortical bone baseline
        else
            sig_i = 0.020; % Standard Gabriel 1996
        end

    otherwise
        error('Unsupported tissue type: %s. Use ''muscle'' or ''bone''.', tissue_type);
end

% Optional user override of static conductivity
if isfield(opts, 'sigma_dc') && ~isempty(opts.sigma_dc)
    sig_i = opts.sigma_dc;
end

% Compute Cole-Cole dispersion summation:
% Delta_gamma(f) = sum_n (1j * omega * eps0 * delta_eps_n) / (1 + (1j * omega * tau_n)^(1 - alpha_n))
term_sum = zeros(length(f), 1);
for n = 1:4
    jwtau = 1j * omega * tau(n);
    denom = 1 + jwtau .^ (1 - alpha(n));
    numer = 1j * omega * eps0 * delta_eps(n);
    term_sum = term_sum + (numer ./ denom);
end

% Total complex admittivity: gamma = sigma_i + 1j * omega * eps0 * ef + term_sum
gamma = sig_i + 1j * omega * eps0 * ef + term_sum;

% Extract physical quantities
sigma = real(gamma);
eps_abs = imag(gamma) ./ omega;
eps_r = eps_abs / eps0;
phase_deg = atan2(imag(gamma), real(gamma)) * (180 / pi);
loss_tangent = sigma ./ (omega .* eps_abs);

% Output structure
props.f = f;
props.omega = omega;
props.gamma = gamma;
props.sigma = sigma;
props.eps_r = eps_r;
props.eps_abs = eps_abs;
props.phase_deg = phase_deg;
props.loss_tangent = loss_tangent;
props.model = model;
props.tissue_type = tissue;

end
