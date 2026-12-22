function T = sweepRestitution(params, opts)
% sweepRestitution: run sim1d over a grid of settings and collect one row per run
%
%   T = sweepRestitution(params, opts)
%
% params fields (numeric vectors, length >= 1 unless noted):
%   N, massHat, springHat, dampHat, dtMax
% params fields (scalars):
%   vImpactHat, gravityHat
%
% opts:
%   csvPath    output CSV path (written when nonempty)     [default ""]
%   earlyStop  passed to sim1d                             [default true]
%   verbose    passed to sim1d                             [default false]

    arguments
        params struct
        opts.csvPath (1,1) string = ""
        opts.earlyStop (1,1) logical = true
        opts.verbose (1,1) logical = false
    end

    vecN      = params.N(:);
    vecMass   = params.massHat(:);
    vecSpring = params.springHat(:);
    vecDamp   = params.dampHat(:);
    vecDtMax  = params.dtMax(:);

    nRuns = numel(vecDtMax) * numel(vecDamp) * numel(vecSpring) * ...
        numel(vecMass) * numel(vecN);

    runN            = nan(nRuns,1);
    runMass         = nan(nRuns,1);
    runSpring       = nan(nRuns,1);
    runDamp         = nan(nRuns,1);
    runDtMax        = nan(nRuns,1);
    dt              = nan(nRuns,1);
    KEratio         = nan(nRuns,1);
    e               = nan(nRuns,1);
    LambdaTheory    = nan(nRuns,1);
    LambdaMeasured  = nan(nRuns,1);
    tFirst          = nan(nRuns,1);
    tTurn           = nan(nRuns,1);
    tOpen           = nan(nRuns,1);
    tLastTouch      = nan(nRuns,1);
    nContacts       = nan(nRuns,1);
    tLost           = nan(nRuns,1);
    tWaveBottom     = nan(nRuns,1);
    tRoundTrip      = nan(nRuns,1);
    vBefore         = nan(nRuns,1);
    vAfter          = nan(nRuns,1);
    EchainFrac      = nan(nRuns,1);
    maxOverlap      = nan(nRuns,1);
    stepsRun        = nan(nRuns,1);

    iRun = 0;
    for dtMaxV = vecDtMax.'
        for dampV = vecDamp.'
            for springV = vecSpring.'
                for massV = vecMass.'
                    for nV = vecN.'
                        iRun = iRun + 1;
                        [r, lt, lm, info] = sim1d(dampV, nV, massV, springV, ...
                            scalVImpactHat=params.vImpactHat, ...
                            scalGravityHat=params.gravityHat, ...
                            scalTimeStepMax=dtMaxV, ...
                            earlyStop=opts.earlyStop, ...
                            verbose=opts.verbose);

                        if isempty(r), r = NaN; end
                        if isempty(lt), lt = NaN; end
                        if isempty(lm), lm = NaN; end

                        runN(iRun)      = nV;
                        runMass(iRun)   = massV;
                        runSpring(iRun) = springV;
                        runDamp(iRun)   = dampV;
                        runDtMax(iRun)  = dtMaxV;

                        KEratio(iRun) = r;
                        eVal = sqrt(max(r, 0));
                        if isnan(r)
                            eVal = NaN;
                        end
                        e(iRun) = eVal;
                        LambdaTheory(iRun)   = lt;
                        LambdaMeasured(iRun) = lm;

                        dt(iRun)         = scalarOrNaN(info.dt);
                        tFirst(iRun)     = scalarOrNaN(info.tFirst);
                        tTurn(iRun)      = scalarOrNaN(info.tTurn);
                        tOpen(iRun)      = scalarOrNaN(info.tOpen);
                        tLastTouch(iRun) = scalarOrNaN(info.tLastTouch);
                        nContacts(iRun)  = scalarOrNaN(info.nContacts);
                        tLost(iRun)      = scalarOrNaN(info.tLost);
                        tWaveBottom(iRun)= scalarOrNaN(info.tWaveBottom);
                        tRoundTrip(iRun) = scalarOrNaN(info.tRoundTrip);
                        vBefore(iRun)    = scalarOrNaN(info.vBefore);
                        vAfter(iRun)     = scalarOrNaN(info.vAfter);
                        EchainFrac(iRun) = scalarOrNaN(info.EchainFrac);
                        maxOverlap(iRun) = scalarOrNaN(info.maxOverlap);
                        stepsRun(iRun)   = scalarOrNaN(info.stepsRun);

                        if mod(iRun, 50) == 0 || iRun == nRuns
                            fprintf('run %d/%d\n', iRun, nRuns);
                        end
                    end
                end
            end
        end
    end

    runVImpact  = repmat(params.vImpactHat, nRuns, 1);
    runGravity  = repmat(params.gravityHat, nRuns, 1);

    T = table( ...
        runN, runMass, runSpring, runDamp, runVImpact, runGravity, runDtMax, ...
        dt, KEratio, e, LambdaTheory, LambdaMeasured, ...
        tFirst, tTurn, tOpen, tLastTouch, nContacts, tLost, tWaveBottom, ...
        tRoundTrip, vBefore, vAfter, EchainFrac, maxOverlap, stepsRun, ...
        'VariableNames', { ...
        'N', 'massHat', 'springHat', 'dampHat', 'vImpactHat', 'gravityHat', ...
        'dtMax', 'dt', 'KEratio', 'e', 'LambdaTheory', 'LambdaMeasured', ...
        'tFirst', 'tTurn', 'tOpen', 'tLastTouch', 'nContacts', 'tLost', ...
        'tWaveBottom', 'tRoundTrip', 'vBefore', 'vAfter', 'EchainFrac', ...
        'maxOverlap', 'stepsRun'});

    if strlength(opts.csvPath) > 0
        csvFolder = string(fileparts(opts.csvPath));
        if strlength(csvFolder) > 0 && ~exist(csvFolder, 'dir')
            mkdir(csvFolder);
        end
        writetable(T, opts.csvPath);
    end
end

function v = scalarOrNaN(v)
    if isempty(v)
        v = NaN;
    end
end
