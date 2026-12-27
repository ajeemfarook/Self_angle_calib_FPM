%% convert_tif_to_input_ring.m
% FULL VERSION — QHY5III224C
% Automatically calculates ring NAs from physical geometry.
% Naming: BF_0, BF_1..BF_8, DF1_1..DF1_16, DF2_1..DF2_24 (49 frames)
% Produces data1/LED_RT_input.mat + data1/LED_RT_led_list.csv

clear; clc;

addpath('natsortfiles/'); 

%% ==================== USER SETTINGS ====================

% --- Input: folder of .tif frames, or a single multi-page .tif ---
tif_path = "./f-4.3_usaf_epi";       
out_dir  = 'data1';
in_file  = 'LED_RT';

% --- Optics ---
NA_obj    = 0.50;

% --- Magnification ---
objective_mag = 160 / 4.3;    % 37.2093 (f_obj = 4.3, tube length = 160mm)
system_mag    = 200 / 160;    % 1.25 (200mm tube lens / 160mm standard)
mag_total     = objective_mag * system_mag; % 46.5116
                 
dpix_c    = 3.7;              % QHY5III224C / IMX224 hardware pixel size
lambda    = 0.51858;          % µm (red LED)

% --- Camera: QHY5III224C ---
is_color  = true;             
bayer_pat = 'gbrg';           % Try 'grbg' if colors look wrong

% --- Image rotation ---
rotate_deg = 90;              % Positive = CCW / Left

% --- Ring geometry (physical) ---
z_led_mm       = 30;                        % Vertical height from sample to LED plane (mm)
ring_dia_mm    = [0,  18, 36, 58]; % Outer/center-to-center ring diameters (mm)
ring_radius_mm = ring_dia_mm / 2;           % Radii (mm)
ring_nLEDs     = [1,   8,   16,  24];
ring_start_deg = [0,   0,    0,   0];       % First-LED angle per ring
ring_label     = {'BF_0 (center)','BF ring','DF1 ring','DF2 ring'};

% --- AUTOMATIC NA CALCULATION ---
% Calculates the physical NA for each ring based on radius and height
% Formula: NA = r / sqrt(r^2 + z^2)
ring_na_target = ring_radius_mm ./ sqrt(ring_radius_mm.^2 + z_led_mm^2);
ring_na_target(ring_radius_mm == 0) = 0;    % Ensure center LED is exactly 0

% --- NA specification mode ---
use_na_mode    = false;                     % Set to false to use the auto-calculated physical geometry

% --- Misc ---
bk_region = [];                             % [] = auto 10×10 corners
crop_rect = [];                             % [] = full 640×640 frame

%% =======================================================

%% ---- Load TIF stack ----
fprintf('Loading %s ...\n', tif_path);
if isfolder(tif_path)
    files = dir(fullfile(tif_path, '*.tif'));
    files = natsortfiles(files);
    nF = numel(files);
    info = imfinfo(fullfile(tif_path, files(1).name));
    Ny = info.Height; Nx = info.Width;
    data = zeros(Ny, Nx, nF, 'uint16');
    for m = 1:nF
        data(:,:,m) = imread(fullfile(tif_path, files(m).name));
    end
    actual_names = {files.name};
else
    info = imfinfo(tif_path);
    nF = numel(info);
    Ny = info(1).Height; Nx = info(1).Width;
    data = zeros(Ny, Nx, nF, 'uint16');
    for m = 1:nF
        data(:,:,m) = imread(tif_path, m);
    end
    actual_names = arrayfun(@(k) sprintf('frame_%02d.tif',k), 1:nF, 'UniformOutput',false);
end
fprintf('  %d frames, %dx%d\n', nF, Ny, Nx);

if ~isempty(crop_rect)
    data = data(crop_rect(1):crop_rect(2), crop_rect(3):crop_rect(4), :);
    fprintf('  Cropped to %dx%d\n', size(data,1), size(data,2));
end
[Ny, Nx, nF] = size(data);

%% ---- Demosaic ----
if is_color
    fprintf('  Demosaicking (Bayer=%s) → red channel ...\n', bayer_pat);
    for m = 1:nF
        rgb = demosaic(data(:,:,m), bayer_pat);
        data(:,:,m) = rgb(:,:,1);
    end
end
data = double(data);

%% ---- Rotation ----
if rotate_deg ~= 0
    dirStr = 'CCW/left';
    if rotate_deg < 0, dirStr = 'CW/right'; end
    fprintf('  Rotating frames by %+g° (%s) ...\n', rotate_deg, dirStr);
    data = rotateImageStack(data, rotate_deg);
end

%% ---- HARD verify filename order ----
expected_prefix = [repmat({'BF'},  1, 1 + ring_nLEDs(2)), ...
                   repmat({'DF1'}, 1, ring_nLEDs(3)), ...
                   repmat({'DF2'}, 1, ring_nLEDs(4))];
assert(numel(expected_prefix) == nF, ...
    'Expected %d frames (BF:%d + DF1:%d + DF2:%d), found %d', ...
    numel(expected_prefix), 1+ring_nLEDs(2), ring_nLEDs(3), ring_nLEDs(4), nF);

actual_prefix = cell(1, nF);
for i = 1:nF
    [~, stem, ~] = fileparts(actual_names{i});
    parts = strsplit(stem, '_');
    actual_prefix{i} = parts{1};
end

bad = find(~strcmpi(actual_prefix, expected_prefix), 1);
if ~isempty(bad)
    fprintf('\n*** FILENAME ORDER MISMATCH ***\n');
    for i = max(1,bad-2):min(nF,bad+2)
        marker = '  '; if i==bad, marker = '>>'; end
        fprintf('%s position %2d: file "%s"  prefix "%s"  expected "%s"\n', ...
            marker, i, actual_names{i}, actual_prefix{i}, expected_prefix{i});
    end
    error('Sort order does not match LED construction order.');
end
fprintf('  Filename order verified: 9xBF + 16xDF1 + 24xDF2 ✓\n');

%% ---- Build LED list (must match acquisition order) ----
led_mm  = zeros(0,2);
ringIdx = zeros(0,1);
for k = 1:numel(ring_radius_mm)
    r  = ring_radius_mm(k);
    nL = ring_nLEDs(k);
    if r == 0 || nL == 1
        led_mm(end+1,:) = [0 0];  ringIdx(end+1) = k;  
    else
        th = linspace(0, 2*pi, nL+1); th(end) = [];
        th = th + deg2rad(ring_start_deg(k));
        for j = 1:nL
            led_mm(end+1,:) = r * [cos(th(j)), sin(th(j))];  
            ringIdx(end+1)  = k;                              
        end
    end
end
nLED = size(led_mm,1);
assert(nLED == nF, 'LED count (%d) ≠ frame count (%d)', nLED, nF);

%% ---- Compute NA per LED ----
led_r = vecnorm(led_mm, 2, 2);
unit  = led_mm ./ max(led_r, 1e-9);

if use_na_mode
    na_mag = ring_na_target(ringIdx)';
    na_x   = na_mag .* unit(:,1);
    na_y   = na_mag .* unit(:,2);
    zEff = median(ring_radius_mm(ring_na_target>0) ./ ...
                  sqrt(1./ring_na_target(ring_na_target>0).^2 - 1));
    z_led_mm = zEff;
    fprintf('NA mode: back-computed effective z ≈ %.2f mm\n', zEff);
else
    z_um   = z_led_mm * 1000;
    r_um   = led_r * 1000;
    denom  = sqrt(r_um.^2 + z_um^2);
    na_x   = led_mm(:,1) * 1000 ./ denom;
    na_y   = led_mm(:,2) * 1000 ./ denom;
    na_mag = sqrt(na_x.^2 + na_y.^2);
end

na_design = [na_x, na_y];       % [N 2] ← required shape
DFI_auto  = na_mag > NA_obj;

fprintf('\n--- Ring summary (NA_obj = %.3f) ---\n', NA_obj);
for k = 1:numel(ring_radius_mm)
    mask = (ringIdx == k);
    if mean(DFI_auto(mask)) > 0.5, tag = 'DF'; else, tag = 'BF'; end
    fprintf('  %-14s : %2d LEDs, r=%4.1f mm, NA=%.3f → %s\n', ...
        ring_label{k}, sum(mask), ring_radius_mm(k), mean(na_mag(mask)), tag);
end

% Physics sanity
for k = 1:numel(ring_radius_mm)
    is_bf  = contains(ring_label{k}, 'BF');
    meanNA = mean(na_mag(ringIdx==k));
    if is_bf && meanNA > NA_obj
        warning('Ring "%s" NA=%.2f > NA_obj=%.2f — labeled BF but physics is DF.', ...
                ring_label{k}, meanNA, NA_obj);
    end
    if ~is_bf && meanNA <= NA_obj
        warning('Ring "%s" NA=%.2f ≤ NA_obj=%.2f — labeled DF but physics is BF.', ...
                ring_label{k}, meanNA, NA_obj);
    end
end

%% ---- Background ----
if isempty(bk_region)
    bk_region = [1 10 1 10; Ny-9 Ny Nx-9 Nx];
    fprintf('\nAuto background: 10x10 corners\n');
end
bk1 = zeros(nF,1); bk2 = bk1;
for m = 1:nF
    bk1(m) = mean(reshape(data(bk_region(1,1):bk_region(1,2), ...
                              bk_region(1,3):bk_region(1,4), m), [], 1));
    bk2(m) = mean(reshape(data(bk_region(2,1):bk_region(2,2), ...
                              bk_region(2,3):bk_region(2,4), m), [], 1));
end
fprintf('Background range: [%.0f, %.0f]\n', min([bk1;bk2]), max([bk1;bk2]));

%% ---- metadata ----
metadata = struct();
metadata.objective.na         = NA_obj;
metadata.objective.mag        = mag_total;
metadata.objective.system_mag = 1;
metadata.camera.pixel_size_um = dpix_c;
metadata.illumination.wavelength_um  = lambda;
metadata.illumination.z_distance_mm  = z_led_mm;

metadata.source_list.na_design = na_design;         
metadata.source_list.na_init   = na_design;

metadata.self_cal.na_cal     = NA_obj;
metadata.self_cal.time_cal_s = 0;
metadata.self_cal.DFI        = DFI_auto;

metadata.bk = [bk1'; bk2'];                         

%% ---- Save ----
if ~exist(out_dir,'dir'), mkdir(out_dir); end
mat_path = fullfile(out_dir, [in_file '_input.mat']);
save(mat_path, 'metadata', 'data', '-v7.3');

T = table((1:nLED)', led_mm(:,1), led_mm(:,2), na_mag, DFI_auto, ...
          ring_label(ringIdx)', 'VariableNames', ...
          {'idx','x_mm','y_mm','NA','DFI','ring'});
writetable(T, fullfile(out_dir, [in_file '_led_list.csv']));

fprintf('\n=== Saved ===\n  %s\n  %s\n', ...
        mat_path, fullfile(out_dir, [in_file '_led_list.csv']));
fprintf('  size(data)      = [%d %d %d]\n', size(data));
fprintf('  size(na_design) = [%d %d]\n', size(na_design));
fprintf('  N LEDs          = %d  (1 BF-center + 8 BF + 16 DF1 + 24 DF2)\n', nLED);

%% ---- Verification plots ----
figure('Name','Stack check','Position',[100 100 1500 420]);

subplot(1,3,1);
imagesc(squeeze(mean(data,3))); axis image; colormap gray; colorbar;
title('Mean of stack');

subplot(1,3,2);
plot(1:nF, squeeze(mean(mean(data,1),2)), '-o'); grid on;
xlabel('frame index'); ylabel('mean intensity');
title('Per-frame mean (should decrease monotonically)');

subplot(1,3,3);
hold on;
cols = lines(numel(ring_radius_mm));
for k = 1:numel(ring_radius_mm)
    mask = (ringIdx == k);
    plot(na_design(mask,1), na_design(mask,2), 'o', ...
         'Color', cols(k,:), 'MarkerFaceColor', cols(k,:), ...
         'DisplayName', ring_label{k});
end
th = linspace(0,2*pi,200);
plot(NA_obj*cos(th), NA_obj*sin(th), 'k--', 'DisplayName','NA_obj');
axis equal; grid on;
xlabel('na_x'); ylabel('na_y'); title('LED geometry (NA units)');
legend('Location','bestoutside');

% Frame samples across rings
figure('Name','Frame samples','Position',[100 580 1600 260]);
idx_show = [1, 2, 9, 10, 25, 26, 49];
idx_show = idx_show(idx_show <= nF);
for j = 1:numel(idx_show)
    subplot(1, numel(idx_show), j);
    imshow(data(:,:,idx_show(j)), []);
    title(sprintf('f%d\n%s', idx_show(j), ring_label{ringIdx(idx_show(j))}), ...
          'FontSize', 8);
end

% Rotation sanity
figure('Name','Rotation check','Position',[200 200 900 420]);
subplot(1,2,1);
imagesc(data(:,:,2)); axis image; colormap gray;
title(sprintf('Frame 2 — LED at %s (from na\\_design)', ...
    angleName(atan2d(na_design(2,2), na_design(2,1)))));
subplot(1,2,2);
polarplot(deg2rad(atan2d(na_design(:,2), na_design(:,1))), ...
          sqrt(sum(na_design.^2,2)), 'o');
title('LED angular positions (design)');

fprintf('\n*** VERIFY BEFORE selfCal_main.m ***\n');
fprintf('  1. Frame 1 uniform bright = center LED.\n');
fprintf('  2. Frames 2–9  BF ring, one-sided shadow.\n');
fprintf('  3. Frames 10–25 DF1, strong oblique.\n');
fprintf('  4. Frames 26–49 DF2, dimmest, strong silhouette.\n');
fprintf('  5. "Per-frame mean" plot monotone-decreasing.\n');
fprintf('  6. "Rotation check" — frame 2 shadow on same side as na_design(2,:).\n');
fprintf('\nNext:  selfCal_main.m  →  merge na_calib  →  onlineCal_main.m\n');

%% ==================== HELPERS ====================

function out = rotateImageStack(data, angle)
    % Rotate [Ny Nx N] stack by `angle` degrees (CCW positive = left).
    angle = mod(angle, 360);
    if angle == 0
        out = data;
    elseif angle == 90
        out = rot90(data, 1);        % 90° CCW = left
    elseif angle == 180
        out = rot90(data, 2);
    elseif angle == 270
        out = rot90(data, 3);        % 90° CW = right
    else
        out = zeros(size(data), 'like', data);
        for m = 1:size(data,3)
            out(:,:,m) = imrotate(data(:,:,m), angle, 'bilinear', 'crop');
        end
        fprintf('  Note: arbitrary angle %g° uses interpolation; corners may be cropped.\n', angle);
    end
end

function s = angleName(theta)
    names = {'E (right)','NE','N (up)','NW','W (left)','SW','S (down)','SE'};
    idx = mod(round(theta/45), 8) + 1;
    s = names{idx};
end
