%% Load required CSI data and define constants
close all;

% === ensure output directory exists ===
outdir = fullfile(pwd,'recon_output');
if ~exist(outdir,'dir')
    mkdir(outdir);
end

outfile = fullfile(outdir,'hp13c_csi_recon.mat');

if exist('rc123','var') && exist('cppm','var') && exist('ppm','var') && exist('igray','var')
    save(outfile, 'rc123', 'cppm', 'ppm', 'igray', '-v7.3');
    fprintf('Saved reconstruction data to %s\n', outfile);
else
    error('Some required variables (rc123, cppm, ppm, igray) are missing.');
end


% 
% %% Load required CSI data and define constants
% close all;
% 
% if exist('rc123','var') && exist('cppm','var') && exist('ppm','var') && exist('igray','var')
%     outfile = 'hp13c_csi_recon.mat';
%     save(outfile, 'rc123', 'cppm', 'ppm', 'igray', '-v7.3');
%     fprintf('Saved reconstruction data to %s\n', outfile);
%     fprintf('Variables saved: rc123 [%d x %d x %d x %d], cppm=%.2f, ppm=%.2f\n', ...
%         size(rc123,1), size(rc123,2), size(rc123,3), size(rc123,4), cppm, ppm);
% else
%     error('Some required variables (rc123, cppm, ppm, igray) are missing. Please verify.');
% end


% === Load CSI reconstruction data ===
% These should be saved at the end of your previous (04) script.
% If not yet saved, modify your earlier script to include:
%   save('hp13c_csi_recon.mat','rc123','cppm','ppm','igray');
load('hp13c_csi_recon.mat','rc123','cppm','ppm','igray');

% === Define ppm axis (increasing for integration) ===
ppm_axis_inc = linspace(cppm - ppm/2, cppm + ppm/2, size(rc123,1));

% === Define peak centers and integration window ===
ppm_pyr = 170.7;    % Pyruvate (adjust if your reference shifts)
ppm_lac = 183.2;    % Lactate
ppm_bic = 163.7;    % Bicarbonate
win_ppm = 0.8;      % ±ppm window for integration

% Print sanity check
fprintf('CSI data loaded: [%d f, %d x, %d y, %d t]\n', size(rc123));
fprintf('ppm axis: %.1f–%.1f ppm, window = ±%.1f ppm\n', min(ppm_axis_inc), max(ppm_axis_inc), win_ppm);

%% ========== Extract time-courses ==========
% Integrate magnitude spectra within windows for each species
spec_pyr_xy_t = integrate_peak(rc123, ppm_axis_inc, ppm_pyr, win_ppm);  % (x,y,t)
spec_lac_xy_t = integrate_peak(rc123, ppm_axis_inc, ppm_lac, win_ppm);
spec_bic_xy_t = integrate_peak(rc123, ppm_axis_inc, ppm_bic, win_ppm);

% Reorder to (t,x,y) for convenience
P = permute(spec_pyr_xy_t, [3 1 2]);     % (t,x,y)
L = permute(spec_lac_xy_t, [3 1 2]);     % (t,x,y)
B = permute(spec_bic_xy_t, [3 1 2]);     % (t,x,y)

FA_pyr=30;
FA_lac=30;
FA_bic=30;


% Optional: normalize by sin(FA) (small-flip scaling)
P = P ./ max(eps, sind(FA_pyr));
L = L ./ max(eps, sind(FA_lac));
B = B ./ max(eps, sind(FA_bic));

T1_pyr = 47;   % seconds (example @ preclinical field)
T1_lac = 45;   % seconds
T1_bic = 50;   % seconds

%% ========== Build convolution kernels ==========
% Lower-triangular kernels for exponential decay
% K(species): Nt x Nt, K_ij = exp(-R*(t_i - t_j)) * Δt for i>=j, otherwise 0.

TR_sec = 3.0;        % repetition time (s) — adjust to your protocol!
Nt = size(rc123, 4); % number of time frames
tsec = (0:Nt-1) * TR_sec;

dt = TR_sec;
t_i = tsec(:);

% Compute effective longitudinal decay (includes flip-induced depletion)
R_pyr = 1/T1_pyr - log(cosd(FA_pyr)) / TR_sec;
R_lac = 1/T1_lac - log(cosd(FA_lac)) / TR_sec;
R_bic = 1/T1_bic - log(cosd(FA_bic)) / TR_sec;


Tdiff = t_i - t_i.';                 % i-j differences
K_lac = dt * exp(-R_lac * max(Tdiff,0)) .* tril(ones(Nt));   % Lactate kernel
K_bic = dt * exp(-R_bic * max(Tdiff,0)) .* tril(ones(Nt));   % Bicarb  kernel


%% ========== Solve for kPL and kPB per voxel (closed-form) ==========
% Model:  L ≈ kPL * (K_lac * P),  B ≈ kPB * (K_bic * P)
% For single-parameter LS: k = (X'Y)/(X'X), with X = K*P (vector at that voxel)
Nx=24;
Ny=24;

kPL_map = nan(Nx, Ny);
kPB_map = nan(Nx, Ny);

% Build Pyruvate AUC mask to skip empty voxels
pyr_auc = squeeze(trapz(tsec, P, 1));         % (x,y)
mask = pyr_auc > 0; % pyr_auc_thresh

for ix = 1:Nx
    for iy = 1:Ny
        if ~mask(ix,iy), continue; end

        Pvec = double(P(:,ix,iy));            % (Nt,1)
        Lvec = double(L(:,ix,iy));
        Bvec = double(B(:,ix,iy));

        if all(~isfinite(Pvec)) || max(Pvec) <= 0
            continue;
        end

        X_L = K_lac * Pvec;                   % driver for Lac
        X_B = K_bic * Pvec;                   % driver for Bic

        % Guard against degenerate denominators
        denomL = sum(X_L.^2);
        denomB = sum(X_B.^2);

        if denomL > 0 && any(isfinite(Lvec))
            kPL = max(0, sum(X_L .* Lvec) / denomL);
        else
            kPL = NaN;
        end

        if denomB > 0 && any(isfinite(Bvec))
            kPB = max(0, sum(X_B .* Bvec) / denomB);
        else
            kPB = NaN;
        end

        kPL_map(ix,iy) = kPL;
        kPB_map(ix,iy) = kPB;
    end
end

% %% ========== Optional smoothing ==========
% if gauss_sigma_px > 0
%     try
%         kPL_map = imgaussfilt(kPL_map, gauss_sigma_px, 'FilterSize', 2*ceil(2*gauss_sigma_px)+1);
%         kPB_map = imgaussfilt(kPB_map, gauss_sigma_px, 'FilterSize', 2*ceil(2*gauss_sigma_px)+1);
%     catch
%         warning('imgaussfilt unavailable. Skipping smoothing.');
%     end
% end


max_kPL = 0.15;   % s^-1 upper limit for colorbar (adjust to your physiology)
max_kPB = 0.15;   % s^-1 for kPB

%% ========== Display raw maps ==========
figure; 
subplot(1,2,1); imagesc(kPL_map.', [0, max_kPL]); axis image off; colorbar; title('k_{PL} (s^{-1})');
subplot(1,2,2); imagesc(kPB_map.', [0, max_kPB]); axis image off; colorbar; title('k_{PB} (s^{-1})');

%% ========== Overlay maps on T1 image ==========
% If you don’t have a registration matrix, we center-fit map into T1 (like your overlays)
igr = double(igray);
igr = (igr - min(igr(:))) / max(eps, (max(igr(:)) - min(igr(:))));
[H, W] = size(igr);

% Prepare colored overlays
cmap = parula(256);

% === Overlay transparency settings ===
overlay_alpha = 0.55;   % 0 = fully transparent (only T1 image)
                        % 1 = fully opaque (only color map)

                        % === Overlay geometry scaling ===
resize_factor = 0.64;   % scales CSI map size relative to T1 image (0.8 = 80%)



% Helper to make overlay
overlay_fun = @(base, map, vmax) ...
    local_overlay_center(base, map, vmax, cmap, overlay_alpha, resize_factor);

% kPL
[kPL_rgb, kPL_leg] = overlay_fun(igr, kPL_map, max_kPL);
figure; imshow(kPL_rgb); title('k_{PL} over T1');
colormap(cmap); colorbar('Ticks',[0, max_kPL], 'TickLabels',{'0', sprintf('%.2f s^{-1}', max_kPL)});
set(gcf,'color','w');

% kPB
[kPB_rgb, kPB_leg] = overlay_fun(igr, kPB_map, max_kPB);
figure; imshow(kPB_rgb); title('k_{PB} over T1');
colormap(cmap); colorbar('Ticks',[0, max_kPB], 'TickLabels',{'0', sprintf('%.2f s^{-1}', max_kPB)});
set(gcf,'color','w');

%% ========== Save outputs (optional) ==========
% imwrite(uint8(255*kPL_rgb), 'kPL_overlay.png');
% imwrite(uint8(255*kPB_rgb), 'kPB_overlay.png');
% save('kPL_kPB_maps.mat','kPL_map','kPB_map','mask','TR_sec','FA_pyr','FA_lac','FA_bic','T1_pyr','T1_lac','T1_bic');

%% ================= LOCAL FUNCTIONS =================
function SxyT = integrate_peak(rc123, ppm_axis_inc, ppm0, halfwin)
    idx = (ppm_axis_inc >= (ppm0 - halfwin)) & (ppm_axis_inc <= (ppm0 + halfwin));
    if nnz(idx) < 2
        SxyT = zeros(size(rc123,2), size(rc123,3), size(rc123,4));
        return;
    end
    spec = abs(rc123(idx, :, :, :));               % (fwin, x, y, t)
    SxyT = squeeze(sum(spec, 1, 'native'));        % (x, y, t)
end

function [rgb_out, legend_vals] = local_overlay_center(igray, map_xy, vmax, cmap, alpha, resize_factor)
    [H,W] = size(igray);
    igr_rgb = repmat(igray, [1,1,3]);

    % Normalize and colorize the map
    M = map_xy.';
    M(M<0) = 0; M(~isfinite(M)) = 0;
    M = min(M, vmax) / max(eps, vmax);

    % Resize to fit center
    sz = round(resize_factor * [H, W]);
    M2 = imresize(M, sz, 'bicubic');

    % Colorize
    Mind = gray2ind(M2, size(cmap,1));
    Mrgb = ind2rgb(Mind, cmap);

    % Composite into center
    [h2,w2,~] = size(Mrgb);
    r0 = floor((H - h2)/2) + 1;
    c0 = floor((W - w2)/2) + 1;

    rgb_out = igr_rgb;
    roi = rgb_out(r0:r0+h2-1, c0:c0+w2-1, :);
    rgb_out(r0:r0+h2-1, c0:c0+w2-1, :) = (1-alpha)*roi + alpha*Mrgb;

    legend_vals = [0, vmax];
end
