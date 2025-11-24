%% ==== FINAL: Dynamic peak-amplitude heatmaps (interpolated, ppm-locked, flipped) ====
% Requires in workspace: rc123 (f,x,y,t), cppm, ppm, igray (T1 image)
% Produces: peak_ppm, ppm_axis_inc, num_frames, amp_maps_t, montage_images, vlims_global
close all;

% ---------- Parameters ----------
peak_ppm       = [162.5, 169.9, 178.3, 182.2];  % Bicarb, Pyruvate, Alanine?, Lactate
num_frames     = min(15, size(rc123,4));          % use up to 15 frames
overlay_alpha  = 0.55;                            % overlay transparency (0..1)
resize_factor  = 0.64;                            % CSI map size relative to T1 (centered)
cmap           = hot(256);                        % colormap for overlays
transpose_maps = false;                           % set true if your spatial orientation needs a transpose

% ---------- Build ppm axis (INCREASING for math/interp) ----------
ppm_axis_inc = linspace(cppm - ppm/2, cppm + ppm/2, size(rc123,1)).';  % [Nf x 1]

% ---------- Optional: lock ppm using Pyruvate peak to correct global offset ----------
pyr_nom   = 171.8;
lock_win  = 3.0;  % ±ppm search window for lock
pyr_mask  = (ppm_axis_inc >= pyr_nom - lock_win) & (ppm_axis_inc <= pyr_nom + lock_win);
spec_roi  = abs(rc123(pyr_mask, :, :, 1:num_frames));                    % (fwin,x,y,t)
mean_spec = squeeze(mean(spec_roi, [2 3 4], 'omitnan'));                 % (fwin,1)
[~, loc_rel]   = max(mean_spec);
idx0        = find(pyr_mask, 1, 'first') - 1;
ppm_pyr_meas = ppm_axis_inc(idx0 + loc_rel);
ppm_shift     = pyr_nom - ppm_pyr_meas;                                  % shift axis to hit nominal Pyr
ppm_axis_corr = ppm_axis_inc + ppm_shift;
fprintf('PPM lock: measured Pyr = %.4f ppm, nominal = %.4f ppm, shift = %+0.4f ppm\n', ...
        ppm_pyr_meas, pyr_nom, ppm_shift);

% ---------- FIX: flip spectral dimension so data increases with ppm ----------
% (This matches your note: "The spectrum should be flipped.")
rc123_inc = flip(rc123, 1);   % now f-index aligns with increasing ppm axis (ppm_axis_corr)

% ---------- Interpolate amplitude at the EXACT ppm targets for all (x,y,t) ----------
[Nf, Nx, Ny, ~] = size(rc123_inc);
rc_abs = abs(rc123_inc(:, :, :, 1:num_frames));                           % (f,x,y,t)
rc2D   = reshape(rc_abs, [Nf, Nx*Ny*num_frames]);                         % (Nf, M)

amp_maps_t = zeros(Nx, Ny, num_frames, numel(peak_ppm), 'like', real(rc_abs)); % (x,y,t,peak)
for p = 1:numel(peak_ppm)
    amp_vec = interp1(ppm_axis_corr, rc2D, peak_ppm(p), 'linear', 'extrap'); % 1 x M
    amp_maps_t(:,:,:,p) = reshape(amp_vec, [Nx, Ny, num_frames]);
end

% ---------- Global intensity scale (preserve TRUE max, e.g., ~39147) ----------
allvals = amp_maps_t(:); allvals = allvals(isfinite(allvals));
if isempty(allvals)
    vmin = 0; vmax = 1;
else
    vmin = 0;                 % anchor at zero
    vmax = max(allvals);      % true global max across peaks & time
    if vmax <= vmin, vmax = vmin + eps; end
end
vlims_global = [vmin, vmax];
fprintf('Global amplitude scale: [%g, %g]\n', vmin, vmax);

% ---------- T1 normalization & montage container ----------
igr = double(igray);
igr = (igr - min(igr(:))) / max(eps, (max(igr(:)) - min(igr(:))));
[H, W] = size(igr);
montage_images = zeros(H, W, 3, numel(peak_ppm)*num_frames); % rows=peaks, cols=time
frame_idx = 1;

% ---------- Build overlays using the SAME vlims_global everywhere ----------
for p = 1:numel(peak_ppm)
    for t = 1:num_frames
        map_xy   = amp_maps_t(:,:,t,p);   % (x,y)
        mont_rgb = local_overlay_center(igr, map_xy, vlims_global, cmap, overlay_alpha, resize_factor, transpose_maps);
        montage_images(:,:,:,frame_idx) = mont_rgb;
        frame_idx = frame_idx + 1;
    end
end

% ---------- Labeled grid: rows=metabolites (ppm), cols=time ----------
figure('Color','w');
tlo = tiledlayout(numel(peak_ppm), num_frames, 'Padding','compact', 'TileSpacing','compact');
for p = 1:numel(peak_ppm)
    for t = 1:num_frames
        nexttile;
        idx = (p-1)*num_frames + t;
        imshow(montage_images(:,:,:,idx)); axis image; box on; xticks([]); yticks([]);
        if p == 1, title(sprintf('t = %d', t), 'FontSize', 10, 'FontWeight', 'bold'); end
        if t == 1, ylabel(sprintf('%.2f ppm', peak_ppm(p)), 'FontSize', 11, 'FontWeight', 'bold'); end
    end
end
xlabel(tlo, 'Time frame', 'FontWeight', 'bold');
ylabel(tlo, 'Metabolite (ppm)', 'FontWeight', 'bold');
title(tlo, 'Dynamic Peak-Amplitude Heatmaps (ppm-locked, interpolated, shared scale)');

% ---------- Shared colorbar legend for the global scale ----------
cbAx = axes('Visible','off'); colormap(cbAx, cmap);
c = colorbar(cbAx, 'Location', 'southoutside');
c.Label.String = 'Amplitude (a.u.), global scale';
c.Ticks = [0 1];
c.TickLabels = {sprintf('%.2g', vlims_global(1)), sprintf('%.2g', vlims_global(2))};
cbAx.Position = [0.12 0.05 0.76 0.02];

% ---------- Sanity check: a voxel spectrum vs corrected ppm with markers ----------
cx = ceil(Nx/2); cy = ceil(Ny/2); ct = min(3, num_frames);
spec = squeeze(abs(rc123_inc(:, cx, cy, ct)));
figure('Color','w');
plot(ppm_axis_corr, spec, 'k-'); set(gca,'XDir','reverse'); grid on; hold on;
yl = ylim;
for p = 1:numel(peak_ppm)
    plot([peak_ppm(p) peak_ppm(p)], yl, '--', 'LineWidth', 1);
end
hold off;
xlabel('ppm'); ylabel('|S|'); title(sprintf('Voxel (%d,%d), t=%d — with target ppm markers', cx, cy, ct));

%% ===== Local helper: centered overlay with shared scaling & resize =====
function rgb_out = local_overlay_center(igray, map_xy, vlims, cmap, alpha, resize_factor, do_transpose)
    [H,W] = size(igray);
    igr_rgb = repmat(igray, [1,1,3]);

    % Normalize map to [0,1] using shared vlims
    M = fliplr(flipud(map_xy));
    if do_transpose, M = M.'; end          % toggle if spatial orientation needs it
    M(~isfinite(M)) = 0;
    vmin = vlims(1); vmax = vlims(2);
    M = (M - vmin) / max(eps, (vmax - vmin)); M = min(max(M,0),1);

    % Resize to center-fit inside the T1
    sz = round(resize_factor * [H, W]);
    M2 = imresize(M, sz, 'bicubic');

    % Colorize
    Mind = gray2ind(M2, size(cmap,1));
    Mrgb = ind2rgb(Mind, cmap);

    % Center placement (bounds-safe)
    [h2,w2,~] = size(Mrgb);
    r0 = floor((H - h2)/2) + 1; c0 = floor((W - w2)/2) + 1;
    x1 = max(1, r0); y1 = max(1, c0);
    x2 = min(H, r0 + h2 - 1); y2 = min(W, c0 + w2 - 1);
    roi_h = x2 - x1 + 1; roi_w = y2 - y1 + 1;

    roi = igr_rgb(x1:x2, y1:y2, :);
    Mr  = Mrgb(1:roi_h, 1:roi_w, :);

    rgb_out = igr_rgb;
    rgb_out(x1:x2, y1:y2, :) = (1 - alpha) * roi + alpha * Mr;
end
