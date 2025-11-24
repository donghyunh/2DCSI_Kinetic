%% ==== FINAL: Dynamic peak-amplitude & ratio heatmaps (ppm-locked, interpolated) ====
% Requires in workspace: rc123 (f,x,y,t), cppm, ppm, igray (T1 image)
close all;

% ---------- Parameters ----------
peak_ppm       = [162.5, 169.9, 178.3, 182.2];  % Bicarb, Pyruvate, Alanine?, Lactate
num_frames     = min(15, size(rc123,4));          % use up to 15 frames
overlay_alpha  = 0.50;                            % overlay transparency (0..1)
resize_factor  = 0.64;                            % CSI map size relative to T1 (centered)
transpose_maps = false;                           % set true if spatial orientation needs transpose
cmap           = hot(256);                        % colormap for overlays

% ---------- Build ppm axis (INCREASING for math/interp) ----------
ppm_axis_inc = linspace(cppm - ppm/2, cppm + ppm/2, size(rc123,1)).';  % [Nf x 1]

% ---------- PPM lock using Pyruvate (correct global offset) ----------
pyr_nom  = 171.86;
lock_win = 3.0;  % ±ppm search window
pyr_mask = (ppm_axis_inc >= pyr_nom - lock_win) & (ppm_axis_inc <= pyr_nom + lock_win);
spec_roi = abs(rc123(pyr_mask, :, :, 1:num_frames));                     % (fwin,x,y,t)
% robust mean over x,y,t:
mean_spec = squeeze(mean(mean(mean(spec_roi, 2, 'omitnan'), 3, 'omitnan'), 4, 'omitnan')); % (fwin,1)
[~, loc_rel]  = max(mean_spec);
idx0          = find(pyr_mask, 1, 'first') - 1;
ppm_pyr_meas  = ppm_axis_inc(idx0 + loc_rel);
ppm_shift     = pyr_nom - ppm_pyr_meas;
ppm_axis_corr = ppm_axis_inc + ppm_shift;
fprintf('PPM lock: measured Pyr = %.4f ppm, nominal = %.4f ppm, shift = %+0.4f ppm\n', ...
        ppm_pyr_meas, pyr_nom, ppm_shift);

% ---------- FIX: flip spectral dimension so data increases with ppm ----------
rc123_inc = flip(rc123, 1);   % now f-index aligns with increasing ppm axis (ppm_axis_corr)

% ---------- Interpolate amplitude at EXACT ppm targets for all (x,y,t) ----------
[Nf, Nx, Ny, ~] = size(rc123_inc);
rc_abs = abs(rc123_inc(:, :, :, 1:num_frames));                           % (f,x,y,t)
rc2D   = reshape(rc_abs, [Nf, Nx*Ny*num_frames]);                         % (Nf, M)

amp_maps_t = zeros(Nx, Ny, num_frames, numel(peak_ppm), 'like', real(rc_abs)); % (x,y,t,peak)
for p = 1:numel(peak_ppm)
    amp_vec = interp1(ppm_axis_corr, rc2D, peak_ppm(p), 'linear', 'extrap'); % 1 x M
    amp_maps_t(:,:,:,p) = reshape(amp_vec, [Nx, Ny, num_frames]);
end

%% ---------- Figure 1: GLOBAL scale across all metabolites & time ----------
allvals = amp_maps_t(:); allvals = allvals(isfinite(allvals));
if isempty(allvals), vmin = 0; vmax = 1;
else
    vmin = 0;                 % anchor at zero
    vmax = max(allvals);      % true global max (preserves your ~3.9e4 max)
    if vmax <= vmin, vmax = vmin + eps; end
end
vlims_global = [vmin, vmax];

% T1 normalization & montage container
igr = double(igray);
igr = (igr - min(igr(:))) / max(eps, (max(igr(:)) - min(igr(:))));
[H, W] = size(igr);
montage_images = zeros(H, W, 3, numel(peak_ppm)*num_frames); % rows=peaks, cols=time
frame_idx = 1;
for p = 1:numel(peak_ppm)
    for t = 1:num_frames
        map_xy   = fliplr(amp_maps_t(:,:,t,p));
        mont_rgb = local_overlay_center(igr, map_xy, vlims_global, cmap, overlay_alpha, resize_factor, transpose_maps);
        montage_images(:,:,:,frame_idx) = mont_rgb;
        frame_idx = frame_idx + 1;
    end
end

figure('Color','w');
tlo1 = tiledlayout(numel(peak_ppm), num_frames, 'Padding','compact', 'TileSpacing','compact');
for p = 1:numel(peak_ppm)
    for t = 1:num_frames
        nexttile;
        idx = (p-1)*num_frames + t;
        imshow(montage_images(:,:,:,idx)); axis image; box on; xticks([]); yticks([]);
        if p == 1, title(sprintf('t = %d', t), 'FontSize', 10, 'FontWeight', 'bold'); end
        if t == 1, ylabel(sprintf('%.2f ppm', peak_ppm(p)), 'FontSize', 11, 'FontWeight', 'bold'); end
    end
end
xlabel(tlo1, 'Time frame', 'FontWeight', 'bold');
ylabel(tlo1, 'Metabolite (ppm)', 'FontWeight', 'bold');
title(tlo1, 'Dynamic Peak-Amplitude Heatmaps — Global Shared Scale');

cbAx1 = axes('Visible','off'); colormap(cbAx1, cmap);
c1 = colorbar(cbAx1, 'Location', 'southoutside');
c1.Label.String = 'Amplitude (a.u.), global scale';
c1.Ticks = [0 1];
c1.TickLabels = {sprintf('%.2g', vlims_global(1)), sprintf('%.2g', vlims_global(2))};
cbAx1.Position = [0.12 0.05 0.76 0.02];

%% ---------- Figure 2: INDIVIDUAL fixed scale per metabolite (row-wise) ----------
vlims_per_peak = zeros(numel(peak_ppm),2);
for p = 1:numel(peak_ppm)
    vals = amp_maps_t(:,:,:,p); vals = vals(isfinite(vals));
    if isempty(vals)
        vlims_per_peak(p,:) = [0 1];
    else
        vminp = prctile(vals, 2);
        vmaxp = prctile(vals, 98);
        if vmaxp <= vminp, vmaxp = vminp + eps; end
        vlims_per_peak(p,:) = [vminp, vmaxp];
    end
end

montage_images_indiv = zeros(H, W, 3, numel(peak_ppm)*num_frames);
frame_idx = 1;
for p = 1:numel(peak_ppm)
    vlims_row = vlims_per_peak(p,:);
    for t = 1:num_frames
        map_xy   = amp_maps_t(:,:,t,p);
        mont_rgb = local_overlay_center(igr, map_xy, vlims_row, cmap, overlay_alpha, resize_factor, transpose_maps);
        montage_images_indiv(:,:,:,frame_idx) = mont_rgb;
        frame_idx = frame_idx + 1;
    end
end

figure('Color','w');
tlo2 = tiledlayout(numel(peak_ppm), num_frames, 'Padding','compact', 'TileSpacing','compact');
for p = 1:numel(peak_ppm)
    for t = 1:num_frames
        nexttile;
        idx = (p-1)*num_frames + t;
        imshow(montage_images_indiv(:,:,:,idx)); axis image; box on; xticks([]); yticks([]);
        if p == 1, title(sprintf('t = %d', t), 'FontSize', 10, 'FontWeight', 'bold'); end
        if t == 1
            yl = sprintf('%.2f ppm\n[%s, %s]', peak_ppm(p), ...
                         num2str(vlims_per_peak(p,1),'%.2g'), num2str(vlims_per_peak(p,2),'%.2g'));
            ylabel(yl, 'FontSize', 10, 'FontWeight', 'bold');
        end
    end
end
xlabel(tlo2, 'Time frame', 'FontWeight','bold');
ylabel(tlo2, 'Metabolite (ppm) & per-row scale', 'FontWeight','bold');
title(tlo2, 'Dynamic Peak-Amplitude Heatmaps — Individual Row Scales');

% ---------- Figure 3: Lac/Pyr ratio heatmaps (one row across time) ----------
[~, pyr_idx] = min(abs(peak_ppm - 171.86));
[~, lac_idx] = min(abs(peak_ppm - 183.3));

pyr_maps = amp_maps_t(:,:,:,pyr_idx);
lac_maps = amp_maps_t(:,:,:,lac_idx);

denom = pyr_maps;
denom(denom < max(eps, prctile(denom(:),1))) = NaN;  % avoid tiny/zero denom
ratio_maps_t = lac_maps ./ denom;                     % (x,y,t)

rvals = ratio_maps_t(:); rvals = rvals(isfinite(rvals));
if isempty(rvals)
    vlims_ratio = [0 1];
else
    vminR = 0;
    vmaxR = prctile(rvals, 98);
    if vmaxR <= vminR, vmaxR = vminR + eps; end
    vlims_ratio = [vminR, vmaxR];
end

montage_images_ratio = zeros(H, W, 3, num_frames);
for t = 1:num_frames
    map_xy = ratio_maps_t(:,:,t);
    mont_rgb = local_overlay_center(igr, map_xy, vlims_ratio, cmap, overlay_alpha, resize_factor, transpose_maps);
    montage_images_ratio(:,:,:,t) = mont_rgb;
end

figure('Color','w');
tlo3 = tiledlayout(1, num_frames, 'Padding','compact', 'TileSpacing','compact');
for t = 1:num_frames
    nexttile;
    imshow(montage_images_ratio(:,:,:,t)); axis image; box on; xticks([]); yticks([]);
    title(sprintf('t = %d', t), 'FontSize', 10, 'FontWeight', 'bold');
end
xlabel(tlo3, 'Time frame', 'FontWeight','bold');
ylabel(tlo3, 'Lac/Pyr', 'FontWeight','bold');
title(tlo3, sprintf('Dynamic Lac/Pyr Ratio Heatmaps — Shared Scale [%.2g, %.2g]', vlims_ratio(1), vlims_ratio(2)));

cbAx3 = axes('Visible','off'); colormap(cbAx3, cmap);
c3 = colorbar(cbAx3, 'Location', 'southoutside');
c3.Label.String = 'Lac / Pyr (a.u.)';
c3.Ticks = [0 1];
c3.TickLabels = {sprintf('%.2g', vlims_ratio(1)), sprintf('%.2g', vlims_ratio(2))};
cbAx3.Position = [0.12 0.05 0.76 0.02];

%% ---------- (Optional) Sanity spectrum with ppm markers ----------
cx = ceil(Nx/2); cy = ceil(Ny/2); ct = min(3, num_frames);
spec = squeeze(abs(rc123_inc(:, cx, cy, ct)));
figure('Color','w');
plot(ppm_axis_corr, spec, 'k-'); set(gca,'XDir','reverse'); grid on; hold on;
yl = ylim; for p = 1:numel(peak_ppm), plot([peak_ppm(p) peak_ppm(p)], yl, '--', 'LineWidth', 1); end
hold off;
xlabel('ppm'); ylabel('|S|'); title(sprintf('Voxel (%d,%d), t=%d — target ppm markers', cx, cy, ct));

%% ===== Helper: centered overlay with scaling & resize =====
function rgb_out = local_overlay_center(igray, map_xy, vlims, cmap, alpha, resize_factor, do_transpose)
    [H,W] = size(igray);
    igr_rgb = repmat(igray, [1,1,3]);

    M = map_xy;
    if do_transpose, M = M.'; end
    M(~isfinite(M)) = 0;
    vmin = vlims(1); vmax = vlims(2);
    M = (M - vmin) / max(eps, (vmax - vmin)); M = min(max(M,0),1);

    sz = round(resize_factor * [H, W]);
    M2 = imresize(M, sz, 'bicubic');

    Mind = gray2ind(M2, size(cmap,1));
    Mrgb = ind2rgb(Mind, cmap);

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
