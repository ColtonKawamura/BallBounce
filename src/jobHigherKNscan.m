% jobHigherKNscan: restitution over chain size N = 3:60 for several
% (springHat, dampHat) settings, each at two time steps

ticStart = tic;

scriptDir = fileparts(mfilename('fullpath'));
outPath   = fullfile(scriptDir, '..', 'data', 'higherK', 'Nscan.csv');
outDir    = fileparts(outPath);
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

vecN = 3:60;

matSettings = [ ...
    0.7, 0.03;     % springHat, dampHat
    1.0, 0.006;
    2.5, 0.0025;
    3.5, 0.0001;
    0.7, 0;
    1.0, 0;
    2.5, 0;
    3.5, 0;
    3.5, 0.006;    % with 0.7, 0.03: the four settings of the Supplemental Material's model figure
    4.0, 0.0025;
    4.5, 0.0001];

nSetting = size(matSettings, 1);
cellTables = cell(nSetting, 1);

for iSetting = 1:nSetting
    springHat = matSettings(iSetting, 1);
    dampHat   = matSettings(iSetting, 2);

    params = struct( ...
        'N',         vecN, ...
        'massHat',   20, ...
        'springHat', springHat, ...
        'dampHat',   dampHat, ...
        'dtMax',     [Inf 0.02], ...
        'vImpactHat', 0.1, ...
        'gravityHat', 0);

    cellTables{iSetting} = sweepRestitution(params);
end

T = vertcat(cellTables{:});
writetable(T, outPath);

for iSetting = 1:nSetting
    T_s = cellTables{iSetting};
    springHat = matSettings(iSetting, 1);
    dampHat   = matSettings(iSetting, 2);

    nNaNRows = sum(isnan(T_s.e));

    maskDefault = isinf(T_s.dtMax);
    maskFine    = ~isinf(T_s.dtMax);
    eDefault    = T_s.e(maskDefault);
    eFine       = T_s.e(maskFine);
    NDefault    = T_s.N(maskDefault);
    NFine       = T_s.N(maskFine);
    [~, locFine] = ismember(NDefault, NFine);
    diffE = abs(eDefault - eFine(locFine));
    [maxDiff, idxMax] = max(diffE, [], 'omitnan');
    NMaxDiff = NDefault(idxMax);

    maxOverlap = max(T_s.maxOverlap, [], 'omitnan');

    fprintf(['springHat=%.2f dampHat=%.4f  NaN rows=%d  ' ...
        'max|e(dt default) - e(dt 0.02)|=%.4f at N=%d  ' ...
        'max overlap=%.3f\n'], ...
        springHat, dampHat, nNaNRows, maxDiff, NMaxDiff, maxOverlap);
end

fprintf('Total runtime: %.1f s\n', toc(ticStart));
