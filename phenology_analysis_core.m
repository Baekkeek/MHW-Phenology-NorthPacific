% =========================================================================
%  phenology_analysis_core.m
%
%  Core analysis pipeline: MHW duration-class phytoplankton phenology
%  in the North Pacific (2003-2024).
%
%  Pipeline:
%    (1) Load pre-processed chl-a / SST arrays, MHW event list, and
%        basin-wide harmonic shapes.
%    (2) Subset to study domain; apply 2x2 block-average (Racault 2012)
%        -> ~0.5 deg effective grid.
%    (3) Classify MHW events into four duration classes:
%          D4  >=400 d  (Extreme / Multi-annual)
%          D3  [200,400) d  (High / Annual)
%          D2  [100,200) d  (Moderate / Sub-annual)
%          D1  <100 d  (Low / Episodic)
%    (4) Identify regional hotspot box per class via 10 x 5 deg event binning.
%        D4(S) is a manually defined subtropical reference box.
%    (5) Extract chl-a and SST within each class box during event windows.
%    (6) Select representative year per class; fit single or double harmonic
%        (switch to double if RMSE improves by >=10%).
%    (7) Extract bloom phenology metrics via fith_peak (r105 threshold).
%    (8) Save results.
%
%  Required helper functions (included in this repository):
%    block_avg.m  -- 2D/3D spatial block-average
%    fith_peak.m  -- bloom initiation / peak / termination detector
%
%  Required input data (available from the corresponding author upon request):
%    chl_sst_data.mat   -- daily chl-a and SST arrays (MHW-period masked)
%    mhw_events.mat     -- MHW event list and SST threshold fields
%    harmonic_shapes.mat -- pixel-level harmonic fit outputs and grid info
%
%  Output:
%    mhw_class_phenology_r105.mat
% =========================================================================

clc; clear; close all;

% --- Set data directory (adjust to your local path) ----------------------
data_dir = '.';          % folder containing the three input .mat files
addpath(data_dir);
% -------------------------------------------------------------------------

%% === Configuration =====================================================
BLOCK        = 2;     % block-average factor (2x2 -> ~0.5 deg grid)
R105_FACTOR  = 1.05;  % bloom threshold = 1.05 x median of harmonic fit

% Study domain [deg]
LON_MIN = 100;  LON_MAX = 240;
LAT_MIN =   0;  LAT_MAX =  50;

% Event-binning cell size for hotspot identification [deg]
LON_BIN_STEP = 10;
LAT_BIN_STEP =  5;

% Duration class thresholds [days]
DUR_EXT_MIN  = 400;   % D4 lower bound
DUR_HIGH_MIN = 200;   % D3 lower bound
DUR_MOD_MIN  = 100;   % D2 lower bound

% D4(S): manually defined subtropical comparison box [deg]
%   Identified as the 5x5 deg max-count cell; expanded to 10x5 deg for
%   spatial consistency with the other class boxes.
EXTS_LON_BOX = [140 150];
EXTS_LAT_BOX = [ 35  40];

% Class labels
classes   = {'ext','extS','high','mod','low'};
class_nms = {'D4(N)','D4(S)','D3','D2','D1'};

% Representative-year candidate priority per class.
%   D4(N/S): 2024 first — events initiated in 2023 persisted through 2024,
%            making 2024 the year with fullest MHW exposure.
%   D3/D2  : 2023 first (most intense recent event cluster).
%   D1     : 2022 first (highest episodic event count).
year_pri = { [2024 2023 2022 2021 2020], ...   % D4(N)
             [2024 2023 2022 2021 2020], ...   % D4(S)
             [2023 2024 2022 2021 2020], ...   % D3
             [2023 2024 2022 2021 2020], ...   % D2
             [2022 2023 2024 2021 2020] };     % D1

%% === Load ==============================================================
% Note: The harmonic fits shown in the manuscript figures were computed
% using the same method applied to the actual input data. Exact
% reproduction requires the pre-processed data files (available upon request).
%
% Input data are available from the corresponding author upon reasonable
% request. Once obtained, place the files in data_dir and load as follows:
%
%   load(fullfile(data_dir, 'chl_sst_data.mat'), ...
%        'mhw_chl1','mhw_chl2','mhw_chl3', ...
%        'mhw_sst1','mhw_sst2','mhw_sst3', 'ats');
%
%   load(fullfile(data_dir, 'mhw_events.mat'), ...
%        'per_sst_thr','final_re','final_results');
%
%   load(fullfile(data_dir, 'harmonic_shapes.mat'), ...
%        'peak_mhw1_shap','peak_mhw2_shap','peak_mhw3_shap', ...
%        'count_lon','count_lat','new_lon','new_lat');
%
% Required variables after loading:
%   mhw_chl3        [ni x nj x nt]  daily chl-a (MHW periods only)
%   mhw_sst3        [ni x nj x nt]  daily SST   (MHW periods only)
%   per_sst_thr     [ni x nj x nt]  90th-percentile SST threshold
%   ats             [nt x 3]        date array [year month day]
%   final_re        [nevt x 6+]     MHW event list [lon lat startDN endDN dur ...]
%   final_results   [nevt x ...]    supplementary event properties
%   peak_mhw3_shap  [ni x nj x 365] pixel-level harmonic fits (MHW years)
%   count_lon/lat   [ni x nj]       grid coordinates
%   new_lon/lat     index vectors for WP domain subset

% Ensure ats(:,4) is datenum (col 4 may vary across workspace versions)
% ats(:,4) = datenum(ats(:,1:3));

%% === Subset to study domain ============================================
mhw_chl3_w    = mhw_chl3(new_lon, new_lat, :);
mhw_sst3_w    = mhw_sst3(new_lon, new_lat, :);
per_sst_thr_w = per_sst_thr(new_lon, new_lat, :);
X = count_lon(new_lon, new_lat);
Y = count_lat(new_lon, new_lat);

peak1_w = peak_mhw1_shap; if size(peak1_w,1)~=size(X,1); peak1_w=peak1_w(new_lon,new_lat,:); end
peak2_w = peak_mhw2_shap; if size(peak2_w,1)~=size(X,1); peak2_w=peak2_w(new_lon,new_lat,:); end
peak3_w = peak_mhw3_shap; if size(peak3_w,1)~=size(X,1); peak3_w=peak3_w(new_lon,new_lat,:); end

%% === 2x2 block-average (Racault 2012) ==================================
% Single input-side smoothing step only; no output-side filter is applied
% to any derived phenology index.
X_b           = block_avg(X,              BLOCK);
Y_b           = block_avg(Y,              BLOCK);
mhw_chl3_b    = block_avg(mhw_chl3_w,    BLOCK);
mhw_sst3_b    = block_avg(mhw_sst3_w,    BLOCK);
per_sst_thr_b = block_avg(per_sst_thr_w,  BLOCK);
peak1_b       = block_avg(peak1_w,        BLOCK);
peak2_b       = block_avg(peak2_w,        BLOCK);
peak3_b       = block_avg(peak3_w,        BLOCK);

lon_b_1d = X_b(:,1);
lat_b_1d = Y_b(1,:)';

%% === Filter event list to study domain =================================
mask_keep = isfinite(final_re(:,1)) & isfinite(final_re(:,2)) & ...
            final_re(:,1) >= LON_MIN & final_re(:,1) <= LON_MAX & ...
            final_re(:,2) >= LAT_MIN & final_re(:,2) <= LAT_MAX;
final_num2 = final_re(mask_keep, :);
if size(final_results,1) == size(final_re,1)
    final_num = final_results(mask_keep, :);
else
    final_num = final_num2;
end

%% === Duration class split ==============================================
% final_num2 columns: [lon, lat, startDate(datenum), endDate(datenum), duration, ...]
re_extrm = final_num2(final_num2(:,5) >= DUR_EXT_MIN, :);                                    % D4
re_high  = final_num2(final_num2(:,5) >= DUR_HIGH_MIN & final_num2(:,5) < DUR_EXT_MIN, :);  % D3
re_mod   = final_num2(final_num2(:,5) >= DUR_MOD_MIN  & final_num2(:,5) < DUR_HIGH_MIN, :); % D2
re_low   = final_num2(final_num2(:,5) <  DUR_MOD_MIN, :);                                    % D1

event_lists = {re_extrm, re_extrm, re_high, re_mod, re_low}; % D4(S) reuses D4 event list
re_lists_4  = {re_extrm, re_high, re_mod, re_low};

fprintf('Event counts by class:  D4=%d  D3=%d  D2=%d  D1=%d\n', ...
    size(re_extrm,1), size(re_high,1), size(re_mod,1), size(re_low,1));

% Event counts by class:  D4=637  D3=28263  D2=160552  D1=6483377

%% === Identify regional hotspot box per class ============================
% Count events per 10x5 deg cell; select the cell with the maximum count.
lon_bin = LON_MIN : LON_BIN_STEP : LON_MAX;
lat_bin = LAT_MIN : LAT_BIN_STEP : LAT_MAX;

count_maps = cell(1, 4);
sel_lon_lo = nan(1,5);  sel_lon_hi = nan(1,5);
sel_lat_lo = nan(1,5);  sel_lat_hi = nan(1,5);

for c = 1:4
    re_c = re_lists_4{c};
    M = zeros(numel(lon_bin)-1, numel(lat_bin)-1);
    for i = 1:size(M,1)
        for j = 1:size(M,2)
            M(i,j) = sum( re_c(:,1) >= lon_bin(i) & re_c(:,1) <= lon_bin(i+1) & ...
                          re_c(:,2) >= lat_bin(j) & re_c(:,2) <= lat_bin(j+1) );
        end
    end
    count_maps{c} = M;
    [~, idx] = max(M(:));
    [iMax, jMax] = ind2sub(size(M), idx);
    cc = c; if c >= 2, cc = c+1; end  % skip D4(S) slot (index 2)
    sel_lon_lo(cc) = lon_bin(iMax);   sel_lon_hi(cc) = lon_bin(iMax+1);
    sel_lat_lo(cc) = lat_bin(jMax);   sel_lat_hi(cc) = lat_bin(jMax+1);
end
sel_lon_lo(2) = EXTS_LON_BOX(1);  sel_lon_hi(2) = EXTS_LON_BOX(2);
sel_lat_lo(2) = EXTS_LAT_BOX(1);  sel_lat_hi(2) = EXTS_LAT_BOX(2);

fprintf('\nSelected boxes:\n');
for c = 1:5
    fprintf('  %-6s  lon[%g, %g]  lat[%g, %g]\n', ...
        class_nms{c}, sel_lon_lo(c), sel_lon_hi(c), sel_lat_lo(c), sel_lat_hi(c));
end

% Selected boxes:
%   D4(N)   lon[170, 180]  lat[40, 45]
%   D4(S)   lon[140, 150]  lat[35, 40]
%   D3      lon[200, 210]  lat[20, 25]
%   D2      lon[210, 220]  lat[25, 30]
%   D1      lon[140, 150]  lat[10, 15]

%% === Box pixel indices on 0.5 deg grid =================================
for c = 1:5
    cls   = classes{c};
    lon_c = find(lon_b_1d >= sel_lon_lo(c) & lon_b_1d <= sel_lon_hi(c));
    lat_c = find(lat_b_1d >= sel_lat_lo(c) & lat_b_1d <= sel_lat_hi(c));
    eval([cls '_lon = lon_c;']);
    eval([cls '_lat = lat_c;']);
end

%% === Build per-class chl-a / SST during MHW event windows =============
% For each class: retain chl-a and SST values at the box ONLY on days
% that fall within an event's start-to-end window.
for c = 1:5
    cls   = classes{c};
    re_c  = event_lists{c};
    lon_c = eval([cls '_lon']);
    lat_c = eval([cls '_lat']);

    mhw_field  = nan(size(mhw_chl3_b));
    sst_field  = nan(size(mhw_chl3_b));
    rsst_field = nan(size(mhw_chl3_b));

    for ii = 1:size(re_c,1)
        [~, es] = min(abs(ats(:,4) - re_c(ii,3)));
        [~, ee] = min(abs(ats(:,4) - re_c(ii,4)));
        if abs(ats(es,4)-re_c(ii,3)) > 0.5 || abs(ats(ee,4)-re_c(ii,4)) > 0.5, continue; end
        if es > ee, continue; end
        mhw_field (lon_c, lat_c, es:ee) = mhw_chl3_b   (lon_c, lat_c, es:ee);
        sst_field (lon_c, lat_c, es:ee) = mhw_sst3_b   (lon_c, lat_c, es:ee);
        rsst_field(lon_c, lat_c, es:ee) = per_sst_thr_b(lon_c, lat_c, es:ee);
    end
    eval([cls '_mhws  = mhw_field (lon_c, lat_c, :);']);
    eval([cls '_ssts  = sst_field (lon_c, lat_c, :);']);
    eval([cls '_rssts = rsst_field(lon_c, lat_c, :);']);
end

%% === Climatological harmonic shape per class ===========================
% Spatial mean of pixel-level harmonic fits (peak3_b) over the class box.
omega = 2*pi/365;
A_s = [ones(365,1), cos(omega*(1:365))', sin(omega*(1:365))'];
A_d = [ones(365,1), cos(omega*(1:365))', sin(omega*(1:365))', ...
                    cos(2*omega*(1:365))', sin(2*omega*(1:365))'];

for c = 1:5
    cls   = classes{c};
    lon_c = eval([cls '_lon']);
    lat_c = eval([cls '_lat']);
    shap_c = squeeze(mean(mean(peak3_b(lon_c,lat_c,:),1,'omitnan'),2,'omitnan'))';
    eval([cls '_shap = shap_c;']);
end

%% === Representative-year harmonic fit per class ========================
% Try candidate years in priority order; select the first year with
% >30 valid (cloud-free) chl-a days at the box.
% Fit single (3-param) and double (5-param) harmonics; use double if
% RMSE improvement >= 10% (Racault 2012 criterion).
fprintf('\n--- Representative-year harmonic fit ---\n');
year_used      = nan(1,5);
yr_valid_table = struct();

for c = 1:5
    cls   = classes{c};
    re_c  = event_lists{c};
    lon_c = eval([cls '_lon']);
    lat_c = eval([cls '_lat']);

    if ~isempty(re_c)
        yrs_class = unique(year(datetime(re_c(:,3),'ConvertFrom','datenum')))';
    else
        yrs_class = [];
    end
    cand_yrs = unique([year_pri{c}, sort(yrs_class,'descend')], 'stable');

    fprintf('[%-6s]  ', class_nms{c});
    yr_log    = [];
    chosen_yr = NaN;
    raw_chosen = [];

    for cy = cand_yrs
        yr_idx = find(ats(:,1) == cy);
        if isempty(yr_idx), continue; end
        chl_y = mhw_chl3_b(lon_c, lat_c, yr_idx);
        if size(chl_y,3) == 366, chl_y(:,:,60) = []; end  % remove Feb-29
        raw_y   = squeeze(mean(mean(chl_y,1,'omitnan'),2,'omitnan'))';
        n_valid = sum(isfinite(raw_y));
        has_event = ismember(cy, yrs_class);
        fprintf('%d(%d) ', cy, n_valid);
        yr_log = [yr_log; cy, n_valid, has_event]; %#ok<AGROW>
        if isnan(chosen_yr) && n_valid > 30
            chosen_yr  = cy;
            raw_chosen = raw_y;
        end
    end
    fprintf('\n');
    yr_valid_table.(cls) = yr_log;
    year_used(c) = chosen_yr;

    if isnan(chosen_yr)
        sfx = '_clim';
        eval([cls '_shap' sfx ' = ' cls '_shap;']);
        fprintf('  -> no valid year found; using climatology\n');
    else
        sfx    = ['_' num2str(mod(chosen_yr,100))];
        yr_idx = find(ats(:,1) == chosen_yr);
        chl_y  = mhw_chl3_b(lon_c, lat_c, yr_idx);
        if size(chl_y,3) == 366, chl_y(:,:,60) = []; end
        eval([cls '_chlraw' sfx ' = chl_y;']);

        ssts_y = eval([cls '_ssts']);   ssts_y = ssts_y(:,:,yr_idx);
        rsts_y = eval([cls '_rssts']);  rsts_y = rsts_y(:,:,yr_idx);
        if size(ssts_y,3) == 366, ssts_y(:,:,60)=[]; rsts_y(:,:,60)=[]; end
        eval([cls '_ssts'  sfx ' = ssts_y;']);
        eval([cls '_rssts' sfx ' = rsts_y;']);

        valid = isfinite(raw_chosen);
        t_v   = find(valid);
        sin_d = [ones(sum(valid),1), cos(omega*t_v)', sin(omega*t_v)'];
        dou_d = [ones(sum(valid),1), cos(omega*t_v)', sin(omega*t_v)', ...
                                     cos(2*omega*t_v)', sin(2*omega*t_v)'];
        co_s  = sin_d \ raw_chosen(valid)';
        co_d  = dou_d \ raw_chosen(valid)';
        rmse_s = sqrt(mean((raw_chosen(valid)' - sin_d*co_s).^2));
        rmse_d = sqrt(mean((raw_chosen(valid)' - dou_d*co_d).^2));

        if rmse_s > 0 && (rmse_s - rmse_d)/rmse_s >= 0.1
            shap_yr  = (A_d * co_d)';
            mode_str = 'DOUBLE';
        else
            shap_yr  = (A_s * co_s)';
            mode_str = 'SINGLE';
        end
        eval([cls '_shap' sfx ' = shap_yr;']);
        fprintf('  -> year=%d  %s harmonic  (rmse_s=%.4f  rmse_d=%.4f)\n', ...
            chosen_yr, mode_str, rmse_s, rmse_d);
    end
    eval([cls '_sfx = ''' sfx ''';']);
end

%% === Bloom phenology extraction (r105 threshold) =======================
% Bloom threshold = 1.05 x median of the fitted annual cycle (r105).
% fith_peak outputs: pairs [initiation termination], peakDay,
%                   peakValue, bloomDuration.
fprintf('\n--- Phenology extraction ---\n');
for c = 1:5
    cls = classes{c};
    sfx = eval([cls '_sfx']);

    for csfx = {'', sfx}
        s     = csfx{1};
        vshap = [cls '_shap' s];
        if ~exist(vshap,'var'), continue; end
        y_full = eval(vshap);   y_full = y_full(:)';
        thr    = R105_FACTOR * median(y_full,'omitnan');
        if isfinite(thr) && all(isfinite(y_full))
            [pairs, peakDay, peakValue, duration] = fith_peak(y_full, thr);
        else
            pairs=[]; peakDay=[]; peakValue=[]; duration=[];
        end
        eval([cls '_thr_r105'   s ' = thr;']);
        eval([cls '_pairs_r105' s ' = pairs;']);
        eval([cls '_peak_r105'  s ' = peakDay;']);
        eval([cls '_value_r105' s ' = peakValue;']);
        eval([cls '_dur_r105'   s ' = duration;']);
        fprintf('  [%s%-5s]  thr=%.4f  npeaks=%d\n', cls, s, thr, size(pairs,1));
    end
end

%% === Save ==============================================================
out_mat   = 'mhw_class_phenology_r105_github.mat';
save_vars = {'BLOCK','R105_FACTOR', ...
             'sel_lon_lo','sel_lon_hi','sel_lat_lo','sel_lat_hi', ...
             'count_maps','lon_bin','lat_bin','classes','class_nms', ...
             'X_b','Y_b','lon_b_1d','lat_b_1d', ...
             'peak1_b','peak2_b','peak3_b', ...
             'year_used','yr_valid_table'};
for c = 1:5
    cls = classes{c};
    sfx = eval([cls '_sfx']);
    save_vars = [save_vars, ...
        {[cls '_lon'],[cls '_lat'],[cls '_sfx'], ...
         [cls '_mhws'],[cls '_ssts'],[cls '_rssts'], ...
         [cls '_shap'],[cls '_shap' sfx], ...
         [cls '_thr_r105'],    [cls '_pairs_r105'],    [cls '_peak_r105'],    [cls '_value_r105'],    [cls '_dur_r105'], ...
         [cls '_thr_r105' sfx],[cls '_pairs_r105' sfx],[cls '_peak_r105' sfx],[cls '_value_r105' sfx],[cls '_dur_r105' sfx]}]; %#ok<AGROW>
end

fprintf('\nSaving to %s ...\n', out_mat);
save(out_mat, save_vars{:}, '-v7.3', '-nocompression');
fprintf('Done.\n');
