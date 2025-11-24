%% ============================================
% Final: 8x8 Montage + Stacked Plot (array form) + jMRUI FID Export (Real/Imag)
% Assumptions:
%   rc1  : N x 8 x 8 x 15  (spectral points x X x Y x TimeFrames), COMPLEX spectrum
%   cppm : center in ppm
%   ppm  : spectral width in ppm
%
% jMRUI FID format requested: 2 columns [Real  Imag] of time-domain signal (pre-FFT)
% =============================================

close all; clc;

% ---- Axes / sizes ----
ppm_axis = linspace(cppm - ppm/2, cppm + ppm/2, size(rc1, 1)); % N points
nx = 8; ny = 8; nt = 15;
N  = size(rc1, 1);

% ---- Common intensity scale across all voxels/time frames ----
max_intensity = max(abs(rc1(:)))*2;

% =========================
% (1) 8x8 Montage of Spectra (all 15 time frames overlaid)
% =========================
f1 = figure('Color', 'w', 'Name', '8x8 Spectral Montage (15 frames/voxel)');
tiledlayout(nx, ny, 'Padding', 'compact', 'TileSpacing', 'compact');

for x = 1:nx
    for y = 1:ny
        nexttile;
        % Extract N x T and take magnitude for plotting
        spectra = abs(squeeze(rc1(:, x, y, :)));  % N x 15

        hold on;
        for t = 1:nt
            plot(ppm_axis, flipud(spectra(:, t)), 'LineWidth', 1.0);
        end
        plot(ppm_axis, flipud(sum(spectra, 2)), 'r', 'LineWidth', 1.5);

        set(gca, 'XDir', 'reverse');
        xlim([min(ppm_axis) max(ppm_axis)]);
        ylim([0, max_intensity]);  % same scale for all tiles
        title(sprintf('(%d,%d)', x, y), 'FontSize', 8);
        if y == 1, ylabel('Signal'); else, set(gca, 'YTickLabel', []); end
        if x < nx, set(gca, 'XTickLabel', []); end
    end
end
sgtitle('Spectral Montage Across 8×8 Voxels (15 frames each)', 'FontSize', 14);

% =========================
% (2) Stacked Plot for a Selected Voxel (ARRAY FORM — version-robust)
% =========================
x = 5;  y = 5;   % change as needed

Y = abs(squeeze(rc1(:, x, y, :)));  % N x 15
X = ppm_axis(:);

% Sort ppm descending (MRS convention: higher ppm on the left)
[Xs, idx] = sort(X, 'descend');
Ys = Y(idx, :);

labels = arrayfun(@(k) sprintf('t%02d', k), 1:nt, 'UniformOutput', false);

%f2 = figure('Color','w','Name',sprintf('Stacked Spectra (%d,%d)', x, y));
% h = stackedplot(Xs, Ys, 'DisplayLabels', labels);
% title(sprintf('Stacked Spectra at Voxel (%d, %d)', x, y));
% xlabel('Chemical Shift (ppm)');
% ylabel('Signal Intensity');
% set(findobj(h, 'Type', 'Line'), 'LineWidth', 1.1);

% =========================
% (3) jMRUI FID Export (time-domain, two columns: Real  Imag)
%     One file per voxel per time frame:
%     voxel_xYY_yYY_tTT_FID.txt  -> [Real  Imag]
% =========================
outdir_fid = fullfile(pwd, 'jMRUI_FID_exports');
if ~exist(outdir_fid, 'dir'), mkdir(outdir_fid); end

% ---- IMPORTANT: how your spectrum is stored w.r.t. FFT shift ----
% If your rc1 spectra are already "display-style" (zero-frequency centered),
% set spec_is_centered = true, so we do ifft(ifftshift(S)).
% If they are raw FFT output (not centered), set to false, so we just do ifft(S).
spec_is_centered = true;  % <-- change if needed for your pipeline

for xi = 1:nx
    for yi = 1:ny
        % N x 15 complex spectra (frequency domain)
        Sxy = squeeze(rc1(:, xi, yi, :));  % N x 15, complex

        for t = 1:nt
            S = Sxy(:, t);  % N x 1 complex spectrum

            % Convert to time-domain FID
            if spec_is_centered
                % Spectrum has DC at center (common after fftshift for display)
                fid = ifft(ifftshift(S));   % N x 1 complex
            else
                % Spectrum is unshifted (raw FFT order)
                fid = ifft(S);              % N x 1 complex
            end

            % jMRUI: two columns [Real  Imag]
            fid_two_col = [real(fid), imag(fid)];

            % Write file
            fname_fid = fullfile(outdir_fid, sprintf('voxel_x%02d_y%02d_t%02d_FID.txt', xi, yi, t));
            write_jmrui_fid_ascii(fname_fid, fid_two_col);
        end
    end
end

fprintf('jMRUI FID export complete (Real/Imag, time-domain): %s\n', outdir_fid);


%% =========================
% (4) jMRUI FID Export of SUMMED spectra over 15 frames (per voxel)
%     Output: one file per voxel with the time-domain FID [Real  Imag]
%     Folder: jMRUI_FID_exports_SUM
% =========================
outdir_sum = fullfile(pwd, 'jMRUI_FID_exports_SUM');
if ~exist(outdir_sum, 'dir'), mkdir(outdir_sum); end

for xi = 1:nx
    for yi = 1:ny
        % N x 15 complex spectra (frequency domain)
        Sxy = squeeze(rc1(:, xi, yi, :));   % N x 15, complex

        % Sum across the 15 time frames -> N x 1 complex spectrum
        Ssum = sum(Sxy, 2);

        % Convert summed spectrum to time-domain FID
        if spec_is_centered
            fid_sum = ifft(ifftshift(Ssum));   % N x 1 complex
        else
            fid_sum = ifft(Ssum);              % N x 1 complex
        end

        % jMRUI: two columns [Real  Imag]
        fid_two_col_sum = [real(fid_sum), imag(fid_sum)];

        % Write file (one per voxel)
        fname_sum = fullfile(outdir_sum, sprintf('voxel_x%02d_y%02d_SUM_FID.txt', xi, yi));
        write_jmrui_fid_ascii(fname_sum, fid_two_col_sum);
    end
end

fprintf('Summed (over 15 frames) jMRUI FID export complete: %s\n', outdir_sum);


%% =========================
% Local function: write jMRUI FID ASCII (two columns: Real Imag)
% =========================
function write_jmrui_fid_ascii(fname, Y2)
    % Y2: N x 2 matrix -> [Real  Imag]
    fid = fopen(fname, 'w');
    assert(fid>0, 'Cannot open %s for writing.', fname);
    % Minimal, headerless numeric file (as requested): two columns
    % If you ever want comments, prefix with '#' and jMRUI will ignore lines.
    fmt = '%.9g\t%.9g\n';
    fprintf(fid, fmt, Y2.');
    fclose(fid);
end
