% jobHigherKMscan: restitution over ball mass at fixed chain size N for
% several dampHat settings, each at two time steps

ticStart = tic;

scriptDir = fileparts(mfilename('fullpath'));
outPath   = fullfile(scriptDir, '..', 'data', 'higherK', 'mscan.csv');
outDir    = fileparts(outPath);
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

springHat  = 1;
vImpactHat = 0.1;
gravityHat = 0;
vecDampHat = [0 0.0006 0.0025 0.006];

vecN       = [20 40 80];
vecMassMax = [800 1500 3000];
vecDtMax   = [0.02 0.05];
nMass      = 60;

nN    = numel(vecN);
nDt   = numel(vecDtMax);
nDamp = numel(vecDampHat);

cellTables = {};
for iDt = 1:nDt
    for iN = 1:nN
        massHat = logspace(log10(2), log10(vecMassMax(iN)), nMass);

        params = struct( ...
            'N',          vecN(iN), ...
            'massHat',    massHat, ...
            'springHat',  springHat, ...
            'dampHat',    vecDampHat, ...
            'dtMax',      vecDtMax(iDt), ...
            'vImpactHat', vImpactHat, ...
            'gravityHat', gravityHat);

        cellTables{end+1} = sweepRestitution(params);
    end
end

T = vertcat(cellTables{:});
writetable(T, outPath);

for iN = 1:nN
    for iDamp = 1:nDamp
        maskMain = T.N == vecN(iN) & T.dampHat == vecDampHat(iDamp) & ...
            T.dtMax == vecDtMax(1);
        T_s = T(maskMain, :);

        nNaNRows   = sum(isnan(T_s.e));
        lambdaTurn = T_s.tRoundTrip ./ (T_s.tTurn - T_s.tFirst);
        lambdaMin  = min(lambdaTurn, [], 'omitnan');
        lambdaMax  = max(lambdaTurn, [], 'omitnan');
        maxOverlap = max(T_s.maxOverlap, [], 'omitnan');

        fprintf(['N=%d dampHat=%.4f  NaN rows=%d  ' ...
            'LambdaTurn from %.3f to %.3f  max overlap=%.3f\n'], ...
            vecN(iN), vecDampHat(iDamp), nNaNRows, ...
            lambdaMin, lambdaMax, maxOverlap);
    end
end

for iN = 1:nN
    for iDamp = 1:nDamp
        maskFine = T.N == vecN(iN) & T.dampHat == vecDampHat(iDamp) & ...
            T.dtMax == vecDtMax(2);
        maskMain = T.N == vecN(iN) & T.dampHat == vecDampHat(iDamp) & ...
            T.dtMax == vecDtMax(1);
        Tfine = T(maskFine, :);
        Tmain = T(maskMain, :);

        [~, locMain] = ismember(Tfine.massHat, Tmain.massHat);
        diffE = abs(Tfine.e - Tmain.e(locMain));
        [maxDiff, idxMax] = max(diffE, [], 'omitnan');
        massMaxDiff = Tfine.massHat(idxMax);

        fprintf(['dt check N=%d dampHat=%.4f  ' ...
            'max|e(0.05) - e(0.02)|=%.4f at massHat=%.1f\n'], ...
            vecN(iN), vecDampHat(iDamp), maxDiff, massMaxDiff);
    end
end

fprintf('Total runtime: %.1f s\n', toc(ticStart));
