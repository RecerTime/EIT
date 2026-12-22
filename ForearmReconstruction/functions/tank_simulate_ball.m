function [imgH, imgI, masks] = tank_simulate_ball(fmdl, varargin)
% TANK_SIMULATE_BALL Create homogeneous water tank and inhomogeneous plastic ball images.
%
% Matches 3D_EIT_FINAL.pdf (Section 4.1.1 & Appendix E.2):
%   - Background (Uppsala tap water): 0.450 S/m (450 mS/m)
%   - Sample (insulating plastic ball): 1e-12 S/m (1 pS/m)
%   - Ball radius: 2.163 cm
%   - Default ball center: [0.0, 0.0, 4.0] cm (centered in 8.0 cm water column)
%     (For experimental 1 cm radial offset in Sec 6.1, pass struct('x0', 1.0))
%
% Usage:
%   [imgH, imgI, masks] = tank_simulate_ball(fmdl)
%   [imgH, imgI, masks] = tank_simulate_ball(fmdl, opts)

opts.sigma_bg   = 0.450;  % S/m (Uppsala tap water)
opts.sigma_ball = 1e-12;  % S/m (plastic insulator)
opts.eps_r_bg   = 80.0;   % Relative permittivity of water
opts.eps_r_ball = 2.7;    % Relative permittivity of PLA plastic sphere
opts.freq_hz    = [];     % Optional excitation frequency (Hz) for complex admittivity
opts.x0         = 0.0;    % cm
opts.y0         = 0.0;    % cm
opts.z0         = 4.0;    % cm
opts.r_ball     = 2;  % cm

if nargin >= 2 && isstruct(varargin{1})
    user_opts = varargin{1};
    fn = fieldnames(user_opts);
    for i = 1:length(fn)
        opts.(fn{i}) = user_opts.(fn{i});
    end
end

nodes = fmdl.nodes;
elems = fmdl.elems;
centroids = (nodes(elems(:,1),:) + nodes(elems(:,2),:) + ...
             nodes(elems(:,3),:) + nodes(elems(:,4),:)) / 4;

dist_sq = (centroids(:,1) - opts.x0).^2 + ...
          (centroids(:,2) - opts.y0).^2 + ...
          (centroids(:,3) - opts.z0).^2;
mask_ball = dist_sq < (opts.r_ball^2);
mask_bg   = ~mask_ball;

if ~isempty(opts.freq_hz) && opts.freq_hz > 0
    eps0 = 8.854187817e-12;
    omega = 2 * pi * double(opts.freq_hz);
    gamma_bg   = opts.sigma_bg   + 1i * omega * eps0 * opts.eps_r_bg;
    gamma_ball = opts.sigma_ball + 1i * omega * eps0 * opts.eps_r_ball;
else
    gamma_bg   = opts.sigma_bg;
    gamma_ball = opts.sigma_ball;
end

imgH = mk_image(fmdl, gamma_bg);
imgI = imgH;
imgI.elem_data(mask_ball) = gamma_ball;

masks = struct();
masks.ball      = mask_ball;
masks.bone      = mask_ball; % alias for compatibility with existing scripts
masks.bg        = mask_bg;
masks.centroids = centroids;
masks.volumes   = get_elem_volume(fmdl);
masks.center     = [opts.x0, opts.y0, opts.z0];
masks.radius     = opts.r_ball;
masks.eps_r_bg   = opts.eps_r_bg;
masks.eps_r_ball = opts.eps_r_ball;

fprintf('[tank_simulate_ball] Ball simulated at [%.2f, %.2f, %.2f] cm (r=%.3f cm): %d/%d elems (%.2f%%).\n', ...
    opts.x0, opts.y0, opts.z0, opts.r_ball, sum(mask_ball), numel(mask_ball), 100 * mean(mask_ball));

end
