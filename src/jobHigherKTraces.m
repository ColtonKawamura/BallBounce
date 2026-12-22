% jobHigherKTraces: force traces on the ball through single impacts for
% three ball masses and two dampHat settings

scriptDir = fileparts(mfilename('fullpath'));
inPath    = fullfile(scriptDir, '..', 'data', 'higherK', 'mscan.csv');
outPath   = fullfile(scriptDir, '..', 'data', 'higherK', 'traces.csv');
outDir    = fileparts(outPath);
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

Tmscan = readtable(inPath);
maskScan = Tmscan.N == 40 & Tmscan.dtMax == 0.02 & Tmscan.dampHat == 0.0025;
Tsel = Tmscan(maskScan, :);

vecMassTarget = [90.75 127.07 199.05];
vecDampHat    = [0 0.0025];
nCase         = numel(vecMassTarget);

vecMassHat = zeros(nCase, 1);
for iCase = 1:nCase
    [~, idxMin] = min(abs(Tsel.massHat - vecMassTarget(iCase)));
    vecMassHat(iCase) = Tsel.massHat(idxMin);
    T1overTr = (Tsel.tOpen(idxMin) - Tsel.tFirst(idxMin)) / Tsel.tRoundTrip(idxMin);
    fprintf('chosen %d: massHat=%.6f  T1overTr=%.4f  nContacts=%d  e=%.4f\n', ...
        iCase, vecMassHat(iCase), T1overTr, Tsel.nContacts(idxMin), Tsel.e(idxMin));
end

vecCaseId  = [];
vecMassRun = [];
vecDampRun = [];
vecT1Run   = [];
vecNcRun   = [];
vecT       = [];
vecTOverTr = [];
vecVBall   = [];
vecGap     = [];
vecFBall   = [];
vecFDamp   = [];
vecFBot    = [];

for iCase = 1:nCase
    massHat = vecMassHat(iCase);
    for iDamp = 1:numel(vecDampHat)
        dampHat = vecDampHat(iDamp);
        [r, ~, ~, info, trace] = sim1d(dampHat, 40, massHat, 1, ...
            scalVImpactHat=0.1, scalGravityHat=0, scalTimeStepMax=0.02, ...
            earlyStop=true, verbose=false);

        idxFirst = find(trace.gapTop < 1, 1, 'first');
        idxKeep  = idxFirst:25:numel(trace.t);
        nRows    = numel(idxKeep);
        tRel     = trace.t(idxKeep) - info.tFirst;
        T1overTr = (info.tOpen - info.tFirst) / info.tRoundTrip;

        vecCaseId  = [vecCaseId;  repmat(iCase, nRows, 1)];
        vecMassRun = [vecMassRun; repmat(massHat, nRows, 1)];
        vecDampRun = [vecDampRun; repmat(dampHat, nRows, 1)];
        vecT1Run   = [vecT1Run;   repmat(T1overTr, nRows, 1)];
        vecNcRun   = [vecNcRun;   repmat(info.nContacts, nRows, 1)];
        vecT       = [vecT;       tRel(:)];
        vecTOverTr = [vecTOverTr; tRel(:) / info.tRoundTrip];
        vecVBall   = [vecVBall;   trace.vBall(idxKeep)'];
        vecGap     = [vecGap;     trace.gapTop(idxKeep)'];
        vecFBall   = [vecFBall;   trace.FBall(idxKeep)'];
        vecFDamp   = [vecFDamp;   trace.FBallDampUp(idxKeep)'];
        vecFBot    = [vecFBot;    trace.FBottom(idxKeep)'];

        fprintf('run case %d: massHat=%.6f  dampHat=%.4f  T1overTr=%.4f  e=%.4f  nContacts=%d  rows=%d\n', ...
            iCase, massHat, dampHat, T1overTr, sqrt(r), info.nContacts, nRows);
    end
end

Tout = table(vecCaseId, vecMassRun, vecDampRun, vecT1Run, vecNcRun, ...
    vecT, vecTOverTr, vecVBall, vecGap, vecFBall, vecFDamp, vecFBot, ...
    'VariableNames', {'caseId', 'massHat', 'dampHat', 'T1overTr', 'nContacts', ...
    't', 'tOverTr', 'vBall', 'gapTop', 'FBall', 'FBallDampUp', 'FBottom'});
writetable(Tout, outPath);
