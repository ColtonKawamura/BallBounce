function testSim1dDefaults()
% Compare sim1d outputs with stored bit patterns and verify the options.

    scalVImpactHat = 0.1;
    scalGravityHat = 0;

    ref = {
        0.006,  5, 20, 1.0, '3fecf93b8c501f4e', '3ff2389b64a642b8', '3feffffffffffffc'
        0.006, 10, 20, 1.0, '3fe88dfd42b62841', '40047faed13b0b0f', '4003851eb851eb85'
        0.006, 15, 20, 1.0, '3fe39c2203b6ae7e', '400fe30ff022f4c2', '400f0a3d70a3d70a'
        0.006, 25, 20, 1.0, '3fd84590fe1e52bf', '401b54e916f96414', '401b0a3d70a3d70a'
        0.0025, 12, 20, 2.5, '3fe9ace5c57a4fb7', '4013ce94dcb2e637', '40123d70a3d70a3e'
    };

    nRows = size(ref, 1);
    nFail = 0;

    hexDefault   = cell(nRows, 3);
    hexEarly     = cell(nRows, 3);
    stepsDefault = zeros(nRows, 1);
    stepsEarly   = zeros(nRows, 1);
    infoDefault  = cell(nRows, 1);

    for k = 1:nRows
        d  = ref{k, 1};
        N  = ref{k, 2};
        m  = ref{k, 3};
        sp = ref{k, 4};
        [o1, o2, o3, info] = sim1d(d, N, m, sp, ...
            scalVImpactHat=scalVImpactHat, scalGravityHat=scalGravityHat, verbose=false);
        hexDefault(k, :) = {num2hex(o1), num2hex(o2), num2hex(o3)};
        stepsDefault(k)  = info.stepsRun;
        infoDefault{k}   = info;
        [e1, e2, e3, ie] = sim1d(d, N, m, sp, ...
            scalVImpactHat=scalVImpactHat, scalGravityHat=scalGravityHat, ...
            earlyStop=true, verbose=false);
        hexEarly(k, :) = {num2hex(e1), num2hex(e2), num2hex(e3)};
        stepsEarly(k)  = ie.stepsRun;
    end

    % 1. default outputs match stored bit patterns
    for k = 1:nRows
        ok = strcmp(hexDefault{k,1}, ref{k,5}) && strcmp(hexDefault{k,2}, ref{k,6}) ...
             && strcmp(hexDefault{k,3}, ref{k,7});
        if ok
            pf = 'PASS';
        else
            pf = 'FAIL';
            nFail = nFail + 1;
        end
        fprintf('check 1 row %d (damp=%g, N=%d, mass=%g, spring=%g): %s %s %s  %s\n', ...
            k, ref{k,1}, ref{k,2}, ref{k,3}, ref{k,4}, ...
            hexDefault{k,1}, hexDefault{k,2}, hexDefault{k,3}, pf);
    end

    % 2. earlyStop gives the same outputs and fewer steps
    for k = 1:nRows
        ok = strcmp(hexEarly{k,1}, ref{k,5}) && strcmp(hexEarly{k,2}, ref{k,6}) ...
             && strcmp(hexEarly{k,3}, ref{k,7}) && stepsEarly(k) < stepsDefault(k);
        if ok
            pf = 'PASS';
        else
            pf = 'FAIL';
            nFail = nFail + 1;
        end
        fprintf('check 2 row %d: stepsRun default=%d earlyStop=%d  %s\n', ...
            k, stepsDefault(k), stepsEarly(k), pf);
    end

    % 3. lossless energy balance
    [o1, ~, ~, info3] = sim1d(0, 10, 20, 1.0, ...
        scalVImpactHat=scalVImpactHat, scalGravityHat=scalGravityHat, ...
        scalTimeStepMax=0.02, earlyStop=true, verbose=false);
    balErr = abs(o1 + info3.EchainFrac - 1);
    ok = balErr < 1e-4;
    if ok
        pf = 'PASS';
    else
        pf = 'FAIL';
        nFail = nFail + 1;
    end
    fprintf('check 3: |output1 + EchainFrac - 1| = %.3e  %s\n', balErr, pf);

    % 4. timing order for the default case
    info4 = infoDefault{2};
    ok = info4.tFirst < info4.tTurn && info4.tTurn < info4.tOpen && ...
         info4.tOpen <= info4.tLastTouch && info4.tLastTouch < info4.tLost && ...
         info4.tWaveBottom > info4.tFirst && info4.nContacts >= 1;
    if ok
        pf = 'PASS';
    else
        pf = 'FAIL';
        nFail = nFail + 1;
    end
    fprintf('check 4: tFirst=%.4f tTurn=%.4f tOpen=%.4f tLastTouch=%.4f tLost=%.4f tWaveBottom=%.4f nContacts=%d  %s\n', ...
        info4.tFirst, info4.tTurn, info4.tOpen, info4.tLastTouch, info4.tLost, ...
        info4.tWaveBottom, info4.nContacts, pf);

    % 5. time-step cap
    [~, ~, ~, info5] = sim1d(0.006, 10, 20, 1.0, ...
        scalVImpactHat=scalVImpactHat, scalGravityHat=scalGravityHat, ...
        scalTimeStepMax=0.05, verbose=false);
    expectedDt = 2*pi*sqrt(20)*0.005;
    dtDefault  = infoDefault{2}.dt;
    ok = info5.dt == 0.05 && abs(dtDefault - expectedDt) < 1e-12;
    if ok
        pf = 'PASS';
    else
        pf = 'FAIL';
        nFail = nFail + 1;
    end
    fprintf('check 5: capped dt=%.5f default dt=%.5f expected=%.5f  %s\n', ...
        info5.dt, dtDefault, expectedDt, pf);

    % 6. ball that never separates: vAfter and tLost are NaN
    [r, ~, ~, info6] = sim1d(0, 20, 12.873, 1.0, ...
        scalVImpactHat=scalVImpactHat, scalGravityHat=scalGravityHat, ...
        scalTimeStepMax=0.05, earlyStop=true, verbose=false);
    ok = isempty(r) && isequal(size(info6.vAfter), [1 1]) && isnan(info6.vAfter) && ...
         isequal(size(info6.tLost), [1 1]) && isnan(info6.tLost);
    if ok
        pf = 'PASS';
    else
        pf = 'FAIL';
        nFail = nFail + 1;
    end
    fprintf('check 6: isempty(r)=%d isnan(vAfter)=%d isnan(tLost)=%d  %s\n', ...
        isempty(r), isequal(size(info6.vAfter), [1 1]) && isnan(info6.vAfter), ...
        isequal(size(info6.tLost), [1 1]) && isnan(info6.tLost), pf);

    if nFail == 0
        fprintf('ALL PASS\n');
    else
        fprintf('FAILURES: %d\n', nFail);
        error('testSim1dDefaults failed');
    end
end
