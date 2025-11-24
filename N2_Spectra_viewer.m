close all

% Define figure for montage
figure;
tiledlayout(8, 8, 'Padding', 'compact', 'TileSpacing', 'compact'); % 8x8 grid layout

% Define ppm axis (assuming you have 'cppm' and 'ppm' defined)
ppm_axis = linspace(cppm - ppm/2, cppm + ppm/2, size(rc1, 1)); % Frequency axis in ppm
max_intensity = max(abs(rc1(:)));

% Loop through each voxel (8x8 grid)
for x = 1:8
    for y = 1:8
        nexttile; % Create subplot in the grid
        
        % Extract spectrum (512 data points) across 15 time frames
        spectra = squeeze(rc1(:, x, y, :)); % 512 × 15 matrix
        
        % Plot all 15 time frames with transparency
        plot(ppm_axis, flipud(abs(spectra)), 'LineWidth', 1.2); 
        %plot(ppm_axis, abs(spectra), 'LineWidth', 1.2, 'Color', [0 0 1 0.4]);
        hold on;
        
        % Overlay the mean spectrum in bold
        plot(ppm_axis, mean(flipud(abs(spectra)), 2), 'r', 'LineWidth', 1.5);
        
        
        % Formatting
        set(gca, 'XDir', 'reverse'); % Standard convention for ppm axis
        axis tight;
        ylim ([0 max_intensity]);
        %xticks([]); yticks([]); % Remove axis labels for a clean look
        title(sprintf('(%d,%d)', x, y), 'FontSize', 8); % Label voxel coordinates
    end
end

% Add a common title
sgtitle('Spectral Montage Across 8×8 Voxels', 'FontSize', 14);

%%
% Select a specific voxel
x = 1; % Change to the voxel of interest
y = 1;

% Extract spectrum (512 data points) across 15 time frames
spectra = squeeze(rc1(:, x, y, :))'; % 15 × 512 matrix (Time frames as rows)

% Define ppm axis (Ensure ppm_axis matches the data dimension)
%ppm_axis = linspace(10, -10, size(spectra, 2)); % Modify if needed

% Convert to magnitude spectrum
spectra = abs(spectra);

% Create a table with ppm values as column names
%T = array2table(spectra);

% Plot using stackedplot
figure;
h = stackedplot(spectra');

% Formatting
xlabel('Chemical Shift (ppm)');
ylabel('Signal Intensity');
axis off;
set(gcf, 'color', 'w')
title(sprintf('Stacked Spectra at Voxel (%d, %d)', x, y));


%% =======================
%  Export spectra for jMRUI (ASCII)
%  - Creates 64 voxel exports (8x8 grid)
%  - For each voxel:
%       * 15 separate files (one per time frame) with [ppm intensity]
%       * 1 combined file with [ppm t1 t2 ... t15]
%  - Output dir: ./jMRUI_exports
%  - Compatible with jMRUI "Import ASCII" (x-y pairs) or spreadsheet import
% =========================

% ---- Config ----
outdir = fullfile(pwd, 'jMRUI_exports');
if ~exist(outdir, 'dir'), mkdir(outdir); end

% Make sure ppm_axis matches rc1's first dimension
ppm_axis = linspace(cppm - ppm/2, cppm + ppm/2, size(rc1, 1));

% We’ll export magnitudes and keep the conventional ppm decreasing to the right
% (jMRUI can read ascending or descending x; descending is typical in MRS)
ppm_for_save = ppm_axis(:);             % column
flip_ppm     = false;                    % set true if you want to invert orientation in files
if flip_ppm
    ppm_for_save = flipud(ppm_for_save);
end

nF = size(rc1, 1);       % spectral points (e.g., 512)
nx = 8; ny = 8; nt = 15; % your grid and time frames

% ---- Helper: write a jMRUI-friendly ASCII file (two+ columns) ----
function write_jmrui_ascii(fname, X, Ymat)
% Writes text with optional header lines commented by '#'
% X: N×1 (ppm), Ymat: N×M (intensities), columns: [X, Y1, ..., YM]
    fid = fopen(fname, 'w');
    assert(fid>0, 'Cannot open %s for writing.', fname);
    fprintf(fid, '# jMRUI-compatible ASCII export\n');
    fprintf(fid, '# Columns: ppm then one or more intensity columns\n');
    fprintf(fid, '# Points: %d\n', size(X,1));
    fprintf(fid, '# Date: %s\n', datestr(now));
    % Data block
    data = [X, Ymat];
    fmt = [repmat('%.6f\t', 1, size(data,2)-1), '%.6f\n'];
    fprintf(fid, fmt, data.');
    fclose(fid);
end

% % ---- Loop voxels and save ----
% for x = 1:nx
%     for y = 1:ny
%         % Extract 15 spectra for this voxel -> N×T
%         % Note: rc1 is assumed to be (N × X × Y × T)
%         spec_4d = squeeze(rc1(:, x, y, :));   % N × T
%         % magnitude spectra, same as your plotting
%         spec_mag = abs(spec_4d);
% 
%         % Respect "flipud" used in plotting if desired
%         if flip_ppm
%             spec_mag = flipud(spec_mag);
%         end
% 
%         % ---- (A) 15 separate files (one per time frame) ----
%         for t = 1:nt
%             yvec = spec_mag(:, t);
%             fname_t = fullfile(outdir, sprintf('voxel_x%02d_y%02d_t%02d.txt', x, y, t));
%             write_jmrui_ascii(fname_t, ppm_for_save, yvec);
%         end
% 
%         % ---- (B) One combined file with all 15 time points ----
%         fname_all = fullfile(outdir, sprintf('voxel_x%02d_y%02d_ALL.txt', x, y));
%         write_jmrui_ascii(fname_all, ppm_for_save, spec_mag);
%     end
% end
% 
% fprintf('jMRUI ASCII export complete: %s\n', outdir);
