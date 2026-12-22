function testSweepRestitution()
% Check the parameter sweep runner against direct sim1d calls.

    params = struct( ...
        N=[5 10], massHat=20, springHat=[1 2.5], dampHat=0.006, ...
        dtMax=Inf, vImpactHat=0.1, gravityHat=0);
    csvPath = [tempname '.csv'];

    nFail = 0;

    T = sweepRestitution(params, csvPath=string(csvPath));

    % 1. table size
    ok = height(T) == 4 && width(T) == 25;
    if ok
        pf = 'PASS';
    else
        pf = 'FAIL';
        nFail = nFail + 1;
    end
    fprintf('check 1: height=%d width=%d  %s\n', height(T), width(T), pf);

    % 2. row order (springHat, N)
    expectedSpring = [1; 1; 2.5; 2.5];
    expectedN      = [5; 10; 5; 10];
    ok = isequal(T.springHat, expectedSpring) && isequal(T.N, expectedN);
    if ok
        pf = 'PASS';
    else
        pf = 'FAIL';
        nFail = nFail + 1;
    end
    fprintf('check 2: springHat=[%g %g %g %g] N=[%d %d %d %d]  %s\n', ...
        T.springHat(1), T.springHat(2), T.springHat(3), T.springHat(4), ...
        T.N(1), T.N(2), T.N(3), T.N(4), pf);

    % 3. KEratio matches a direct sim1d call
    for k = 1:height(T)
        [r, ~, ~, ~] = sim1d(T.dampHat(k), T.N(k), T.massHat(k), T.springHat(k), ...
            scalVImpactHat=params.vImpactHat, scalGravityHat=params.gravityHat, ...
            scalTimeStepMax=params.dtMax, verbose=false);
        ok = isequal(T.KEratio(k), r);
        if ok
            pf = 'PASS';
        else
            pf = 'FAIL';
            nFail = nFail + 1;
        end
        fprintf('check 3 row %d: KEratio sweep=%s direct=%s  %s\n', ...
            k, num2hex(T.KEratio(k)), num2hex(r), pf);
    end

    % 4. CSV exists and round-trips
    if isfile(csvPath)
        Tcsv = readtable(csvPath);
        ok = height(Tcsv) == 4 && width(Tcsv) == 25 && ...
             isequal(Tcsv.Properties.VariableNames, T.Properties.VariableNames);
        csvInfo = sprintf('rows=%d vars=%d', height(Tcsv), width(Tcsv));
    else
        ok = false;
        csvInfo = 'missing';
    end
    if ok
        pf = 'PASS';
    else
        pf = 'FAIL';
        nFail = nFail + 1;
    end
    fprintf('check 4: csv exists=%d %s  %s\n', isfile(csvPath), csvInfo, pf);

    if isfile(csvPath)
        delete(csvPath);
    end

    if nFail == 0
        fprintf('ALL PASS\n');
    else
        fprintf('FAILURES: %d\n', nFail);
        error('testSweepRestitution failed');
    end
end
