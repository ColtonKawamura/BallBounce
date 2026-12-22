function [scalRatioKE, scalLambdaTheory, scalLambda_Measured, info, trace] = sim1d(scalDampHat, scalNumPart, scalMassHat, scalSpringHat, options)
    % sim1d: 1D ball–chain simulation in fully dimensionless units
%
% Inputs (all hats, dimensionless):
%   scalDampHat     = gamma_hat for the chain (normalized damping)
%   scalNumPart     = N (ball + chain particles)
%   scalMassHat     = m_b/m_c (ball-to-chain mass ratio)
%   scalSpringHat   = k_b/k_c (ball-to-chain spring ratio)
%
% Options:
%   options.scalDampHatBall   = ball damping (same normalization)   [default 1e-5]
%   options.visSim            = logical for visualization           [default false]
%   options.scalPressure      = precompression fraction             [default 0]
%   options.scalGravityHat    = g_hat = g m_c/(k_c d_c)             [default 1e-3]
%   options.scalVImpactHat    = v_hat = v0/(d_c sqrt(k_c/m_c))      [default 0.2]
%   options.scalTimeStepMax   = upper bound on the time step        [default Inf]
%   options.earlyStop         = stop two steps after loss of contact is flagged and the wave has reached the bottom [default false]
%   options.verbose           = print progress messages             [default true]

    arguments
        scalDampHat          (1,1) double
        scalNumPart          (1,1) double
        scalMassHat          (1,1) double  % m_b/m_c
        scalSpringHat        (1,1) double  % k_b/k_c
        options.scalDampHatBall   (1,1) double = scalDampHat
        options.visSim             (1,1) logical = false
        options.scalPressure       (1,1) double = 0.0
        options.scalGravityHat     (1,1) double = .001
        options.scalVImpactHat     (1,1) double = 0.8
        options.scalDiamHat        (1,1) double = 1.0
        options.plotKE    (1,1) logical = false
        options.scalTimeStepMax    (1,1) double = Inf
        options.earlyStop          (1,1) logical = false
        options.verbose            (1,1) logical = true
    end

    %% GPU setup
    useGPU = canUseGPU();
    if useGPU
        gdev = gpuDevice();
        if options.verbose
            fprintf('[sim] GPU detected: %s (%.1f GB)\n', gdev.Name, gdev.TotalMemory/1024^3);
        end
    else
        if options.verbose
            fprintf('[sim] No GPU found — running on CPU.\n');
        end
    end

    if options.verbose
        fprintf('[sim1d] Running simulation with %d particles, %d damping, %d massHat,  %d springHat %d scvHat\n', ...
            scalNumPart, scalDampHat, scalMassHat, scalSpringHat, options.scalVImpactHat);
    end

    savePosVel = true;

    if options.visSim
        figVis = figure('Name', '1D Simulation');
        % gifPath = fullfile('~/Desktop/', 'sim1d.gif');
    end

    %% physical constant calculations (dimensionless hats, chain-based)

    % base chain scales: d_c* = 1, m_c* = 1, k_c* = 1
    scalDiamChain   = 1;  % d_c
    scalMassChain   = 1;  % m_c
    scalSpringChain = 1;  % k_c

    % interpret input hats:
    %   scalMassHat   = m_b/m_c
    %   scalSpringHat = k_b/k_c
    %
    % so in these units:
    %   m_b* = scalMassHat,   m_c* = 1
    %   k_b* = scalSpringHat, k_c* = 1
    scalMassBall   = scalMassHat   * scalMassChain;
    scalSpringBall = scalSpringHat * scalSpringChain;

    % natural frequencies
    scalNatFreqChain = sqrt(scalSpringChain / scalMassChain);  % chain
    scalNatFreqBall  = sqrt(scalSpringBall      / scalMassBall);    % ball

    % damping (chain and ball)
    scalDamp     = 2 * scalDampHat             * sqrt(scalSpringChain * scalMassChain);
    scalDampBall = 2 * options.scalDampHatBall * sqrt(scalSpringBall       * scalMassBall);

    % gravity: hat{g} = g m_c/(k_c d_c); here m_c = k_c = d_c = 1
    scalGravity  = options.scalGravityHat;

    % total simulation time ~ one round trip along the chain
    scalWavespeed = sqrt(scalSpringChain / scalMassChain) * scalDiamChain;
    scalTimeTotal = 50 * scalNumPart * scalDiamChain / scalWavespeed;

    % time step: fraction of ball period
    scalOmega     = scalNatFreqBall;
    scalPeriod    = 2 * pi / scalOmega;
    scalTimeStep  = scalPeriod * 0.005;
    scalTimeStep = min(scalTimeStep, options.scalTimeStepMax);

    scalTimeStepHalf        = 0.5 * scalTimeStep;
    scalTimeStepHalfSquared = 0.5 * scalTimeStep^2;
    scalLogInterval         = 1000;

    %% dimensionless impact velocity
    scalVImpact = options.scalVImpactHat;   % v_hat
    if options.verbose
        fprintf('[params] vImpact_hat = %.3f\n', scalVImpact);
    end

    % displacement per timestep at impact (in diameters)
    scalStepDisp = scalVImpact * scalTimeStep / scalDiamChain;
    if options.verbose
        fprintf('[params] v_hat * dt / d_c = %.3f (diameters per step)\n', scalStepDisp);
    end

    if scalStepDisp > 0.2
        error(['[sim] Impact displacement per step is %.2f diameters (v_hat dt / d_c). ' ...
                 'Reduce scalTimeStep or scalVImpact.'], ...
                 scalStepDisp);
    end

    %% pre allocations

    % masses
    vecMass        = ones(scalNumPart,1) * scalMassChain;   % chain
    vecMass(1)     = scalMassBall;                     % ball

    % damping
    vecDamp        = ones(scalNumPart,1) * scalDamp;
    vecDamp(1)     = scalDampBall;

    % positions (precompressed by "pressure" factor)
    vecPosX = ((0:scalNumPart-1) * scalDiamChain * (1 - options.scalPressure))';

    % ball starts two diameter above first chain particle
    vecPosX(1) = vecPosX(2) - 2*scalDiamChain;

    % velocities and accelerations
    vecVelocityX        = zeros(scalNumPart,1);
    vecAccelerationX    = zeros(scalNumPart,1);
    vecAccelerationX_old= zeros(scalNumPart,1);

    vecTime          = 0:scalTimeStep:scalTimeTotal;
    scalMaxTimeSteps = length(vecTime);
    scalVisInterval  = 1;

    if savePosVel
        matPosX   = zeros(scalNumPart, scalMaxTimeSteps);
        matVelX   = zeros(scalNumPart, scalMaxTimeSteps);
        matAccelX = zeros(scalNumPart, scalMaxTimeSteps);
    end

    %% edge list (spring connectivity)

    vecSour = [(1:scalNumPart-1)'; (2:scalNumPart)'];
    vecDest = [(2:scalNumPart)';   (1:scalNumPart-1)'];

    vecDistRest    = repmat(scalDiamChain * (1 - options.scalPressure), 2*(scalNumPart-1), 1);
    vecSpringConst = ones(2*(scalNumPart-1), 1) * scalSpringChain;
    vecSpringConst(1)           = scalSpringBall;   % ball -> first chain
    vecSpringConst(scalNumPart) = scalSpringBall;   % first chain -> ball

    % zero velocities/accelerations, then set impact velocity of ball
    vecVelocityX(:)        = 0;
    vecAccelerationX_old(:)= 0;
    vecVelocityX(1)        = scalVImpact;

    %% GPU transfer

    if useGPU
        vecPosX             = gpuArray(vecPosX);
        vecVelocityX        = gpuArray(vecVelocityX);
        vecAccelerationX_old= gpuArray(vecAccelerationX_old);
    end

    ticLoop = tic;

    if savePosVel
        matPosX(:, 1)   = gather(vecPosX);
        matVelX(:, 1)   = gather(vecVelocityX);
        matAccelX(:, 1) = gather(vecAccelerationX_old);
    end

    % --- wave-arrival detection state (used by both analysis and visSim) ---
    idxFirstContactLoop   = [];     % first-contact index during integration
    velBackgroundLoop     = NaN;    % background |v_{N-1}| before contact
    flagWaveReachedBottom = false;  % has the wave reached the bottom yet?
    idxWaveArrivalLoop    = [];     % index when wave first hits bottom
    scalBottomArrivalThresh          = 1e-3;   % same +1e-4 as in analysis
    flagLostContact = false;    % has the ball lost contact with the chain yet?
    hadContact      = false;    % has contact ever occurred?
    idxWaveArrivalTopPred = Inf;
    idxLastContactLoop = []; % index of last contact during integration
    scalLostContactTol = 0.9;                  % extra gap in units of d_c
    scalLostContactThresh = scalDiamChain + scalLostContactTol;
    scalOverlapBottomTol = 5e-2 * scalDiamChain;

    %% impact timing and energy diagnostics
    scalRestLen = scalDiamChain * (1 - options.scalPressure);
    info = struct();
    info.dt          = scalTimeStep;
    info.stepsRun    = 1;
    info.tFirst      = NaN;
    info.tTurn       = NaN;
    info.tOpen       = NaN;
    info.tLastTouch  = NaN;
    info.nContacts   = 0;
    info.tLost       = NaN;
    info.tWaveBottom = NaN;
    info.tRoundTrip  = 2*(scalNumPart-1)*scalDiamChain/scalWavespeed;
    info.vBefore     = NaN;
    info.vAfter      = NaN;
    info.EchainFrac  = NaN;
    info.maxOverlap  = -Inf;
    prevInContact    = false;

%% main time integration

    for step = 2:scalMaxTimeSteps

        if mod(step, scalLogInterval) == 0
            if options.verbose
                fprintf('[chain1d]   step %d / %d  (%.0f%%, %.1f s)\n', ...
                    step, scalMaxTimeSteps, 100*step/scalMaxTimeSteps, toc(ticLoop));
            end
        end

        % update positions and velocities
        vecPosX      = vecPosX + vecVelocityX*scalTimeStep + vecAccelerationX_old.*scalTimeStepHalfSquared;
        vecVelocityX = vecVelocityX + vecAccelerationX_old * scalTimeStepHalf;

        % spring forces
        vecForceEdge = forceLaw(vecPosX, vecSour, vecDest, vecDistRest, vecSpringConst);
        vecForceX    = accumarray(vecSour, vecForceEdge, [scalNumPart, 1]);

        % damping forces
        vecDampForce = -vecDamp .* vecVelocityX;
        inContactNow = (vecPosX(2) - vecPosX(1)) < scalDiamChain;
        vecDampForce(1) = -scalDampBall * vecVelocityX(1) * inContactNow;
        vecForceX = vecForceX + vecDampForce;

        % gravity on all particles
        % vecForceX = vecForceX + vecMass * scalGravity;
        % gravity on ball
        vecForceX(1) = vecForceX(1) + vecMass(1) * scalGravity;

        % bottom particle fixed
        vecForceX(scalNumPart) = 0;

        % update acceleration and complete velocity Verlet
        vecAccelerationX      = vecForceX ./ vecMass;
        vecVelocityX          = vecVelocityX + vecAccelerationX * scalTimeStepHalf;
        vecAccelerationX_old  = vecAccelerationX;

        info.stepsRun = step;
        vecOverlapStep = scalRestLen - (gather(vecPosX(2:scalNumPart)) - gather(vecPosX(1:scalNumPart-1)));
        info.maxOverlap = max(info.maxOverlap, max(vecOverlapStep));
        if ~isempty(idxFirstContactLoop) && isnan(info.tTurn) && gather(vecVelocityX(1)) <= 0
            info.tTurn = vecTime(step);
        end

        if savePosVel
            matPosX(:, step)   = gather(vecPosX);
            matVelX(:, step)   = gather(vecVelocityX);
            matAccelX(:, step) = gather(vecAccelerationX);
        end

        % --- record first contact during integration ---
        if isempty(idxFirstContactLoop) && inContactNow
            idxFirstContactLoop = step;
        end
        if isnan(info.tFirst) && inContactNow
            info.tFirst  = vecTime(step);
            info.vBefore = gather(vecVelocityX(1));
        end

        % --- once we know first contact, build same background as analysis ---
        if ~isempty(idxFirstContactLoop) && isnan(velBackgroundLoop)
            velSecondToLastHist = matVelX(scalNumPart-1, 1:idxFirstContactLoop-1);
            velBackgroundLoop   = mean(abs(velSecondToLastHist));
        end

        % --- wave arrival at bottom: SAME criterion as analysis ---
        % if ~flagWaveReachedBottom && ~isnan(velBackgroundLoop)
        %     if abs(gather(vecVelocityX(scalNumPart-1))) > velBackgroundLoop + scalBottomArrivalThresh
        %         flagWaveReachedBottom = true;
        %         idxWaveArrivalLoop    = step;  % store index for analysis
        %         idxWaveArrivalTopPred = idxFirstContactLoop + 2*(idxWaveArrivalLoop - idxFirstContactLoop);
        %     end
        % end
        % --- wave arrival at bottom: overlap-based criterion ---
        if ~flagWaveReachedBottom && ~isempty(idxFirstContactLoop) && step >= idxFirstContactLoop
            % center–center distance between second-to-last and last particle
            distBottom    = vecPosX(scalNumPart) - vecPosX(scalNumPart-1);
            overlapBottom = scalDiamChain - abs(distBottom);   % > 0 means geometric overlap

            if overlapBottom > scalOverlapBottomTol
                flagWaveReachedBottom = true;
                idxWaveArrivalLoop    = step;  % store index for analysis
                idxWaveArrivalTopPred = idxFirstContactLoop + 2*(idxWaveArrivalLoop - idxFirstContactLoop);
            end
        end
        if ~isempty(idxWaveArrivalLoop) && isnan(info.tWaveBottom)
            info.tWaveBottom = vecTime(idxWaveArrivalLoop);
        end

        % --- contact / loss-of-contact tracking with tolerant separation ---
        % center–center distance between ball (1) and first chain particle (2)
        distBC = vecPosX(2) - vecPosX(1);

        if inContactNow
            % we are in geometric contact
            hadContact = true;
        elseif hadContact && ~flagLostContact
            % we have had contact before; check if we are *really* separated
            if distBC > scalLostContactThresh
                idxLastContactLoop = step;
                flagLostContact    = true;   % first time we lose contact after having contact
                vecVelChain = gather(vecVelocityX(2:scalNumPart));
                vecPosChain = gather(vecPosX(2:scalNumPart));
                scalEChain  = 0.5 * sum(vecMass(2:scalNumPart) .* vecVelChain.^2) ...
                            + 0.5 * scalSpringChain * sum(max(0, scalRestLen - ...
                              (vecPosChain(2:end) - vecPosChain(1:end-1))).^2);
                info.EchainFrac = scalEChain / (0.5 * scalMassBall * info.vBefore^2);
            end
            % if distBC <= scalLostContactThresh, we stay in a "near-contact" regime
            % and do not mark loss of contact yet
        end

        if inContactNow && ~flagLostContact
            info.tLastTouch = vecTime(step);
            if ~prevInContact
                info.nContacts = info.nContacts + 1;
            end
        end
        if ~isnan(info.tFirst) && isnan(info.tOpen) && prevInContact && ~inContactNow
            info.tOpen = vecTime(step-1);
        end
        if flagLostContact && isnan(info.tLost)
            info.tLost = vecTime(idxLastContactLoop);
        end
        prevInContact = inContactNow;

        if options.visSim && mod(step, scalVisInterval) == 0
            figure(figVis); cla;

           for p = 1:scalNumPart
                theta = linspace(0, 2*pi, 64);
                cx    = gather(vecPosX(p));

                % default color
                col = 'w';
                if p == 2 && step >= idxWaveArrivalTopPred, col = 'y'; end   % yellow

                % ball (p == 1) turns cyan after loss of contact
                if p == 1 && flagLostContact
                    col = 'c';
                end

                % last particle turns red once wave reached bottom
                if p == scalNumPart && flagWaveReachedBottom
                    col = 'r';
                end

                plot(cx + (scalDiamChain/2)*cos(theta), ...
                     (scalDiamChain/2)*sin(theta), col);
                hold on;
            end


            axis equal;
            grid on;
            drawnow;

        end

        if options.earlyStop && flagLostContact && flagWaveReachedBottom && ...
                step >= max(idxLastContactLoop, idxWaveArrivalLoop) + 2
            break
        end
    end

%% force trace over the steps run

    if nargout >= 5
        stepsRun    = info.stepsRun;
        vecPosRun   = matPosX(:, 1:stepsRun);
        vecVelRun   = matVelX(:, 1:stepsRun);
        vecGapTop   = vecPosRun(2, :) - vecPosRun(1, :);
        vecVBall    = vecVelRun(1, :);
        trace = struct();
        trace.t           = vecTime(1:stepsRun);
        trace.vBall       = vecVBall;
        trace.gapTop      = vecGapTop;
        trace.FBall       = scalSpringBall * max(0, scalRestLen - vecGapTop);
        trace.FBallDampUp = scalDampBall * vecVBall .* (vecGapTop < scalDiamChain);
        trace.FBottom     = scalSpringChain * max(0, scalRestLen - ...
            (vecPosRun(scalNumPart, :) - vecPosRun(scalNumPart-1, :)));
    end

%% analysis: first contact

    % vecBallPosX      = matPosX(1,:);
    % vecChainLeadPosX = matPosX(2,:);
    %
    % % center–center distance between ball and first chain particle
    % vecDistBC = vecChainLeadPosX - vecBallPosX;      % units: diameters
    %
    % % strict contact (original criterion)
    % vecInContactStrict = vecDistBC < scalDiamChain;
    % idxFirstContact    = find(vecInContactStrict, 1, 'first');
    idxFirstContact = idxFirstContactLoop;
    idxLastContact = idxLastContactLoop;


%% analysis: "last" contact


    % tolerant contact: still "close" if within (d_c - tol)
    % scalLastContactTolAbs   = options.scalLastContactTol * scalDiamChain;
    % scalThreshLastContact   = scalDiamChain - scalLastContactTolAbs;

    % search only after first contact, in a relative window
    % vecDistBCAfter    = vecDistBC(idxFirstContact:end);
    % idxLastContactRel = find(vecDistBCAfter < scalThreshLastContact, 1, 'last');
    %
    % if isempty(idxLastContactRel)
    %     % no clear "last contact" within tolerance; fall back to first
    %     warning('[last contact] no tolerant separation found; using first contact index');
    %     idxLastContact = idxFirstContact;
    % else
    %     % convert relative index back to absolute
    %     idxLastContact = idxFirstContact - 1 + idxLastContactRel;
    % end
    %

    % % clamp indices to valid range
    idxFirstContact = max(1, min(idxFirstContact, numel(vecTime)));
    idxLastContact  = max(1, min(idxLastContact,  numel(vecTime)));


%% wave arrival bottom & top (use loop indices)

    % bottom arrival time: use the loop-detected index
    if flagWaveReachedBottom == false
        warning("Did not detect wave reaching bottom.");
        scalRatioKE = NaN;
        scalLambdaTheory = NaN;
        scalLambda_Measured = NaN;
        trace = struct('t', NaN, 'vBall', NaN, 'gapTop', NaN, ...
            'FBall', NaN, 'FBallDampUp', NaN, 'FBottom', NaN);
        return
    end
    scalTimeWaveArrivalBottom = vecTime(idxWaveArrivalLoop) - vecTime(idxFirstContactLoop);

%% measured wavespeed

    scalWaveSpeed_Measured = (scalNumPart-1)*scalDiamChain / scalTimeWaveArrivalBottom;
    if options.verbose
        fprintf('[analysis] c_measured: %.4f\n', scalWaveSpeed_Measured);
    end

    scalWaveSpeed_Theory = sqrt(scalSpringChain / scalMassChain) * scalDiamChain;
    if options.verbose
        fprintf('[analysis] c_theory:   %.4f\n', scalWaveSpeed_Theory);
    end

%% estimated time and index of wave arrival back at top

    % use the predicted top-arrival index from the loop (same as yellow marker)
    idxWaveArrivalTop      = idxWaveArrivalTopPred;
    scalTimeWaveArrivalTop = vecTime(idxWaveArrivalTop);

    if options.verbose
        fprintf('[analysis] t_wave_top: %.4f\n', scalTimeWaveArrivalTop);
    end

%% kintetic energy

    vecBallVel = matVelX(1,:);
    vecKE      = 0.5 * scalMassBall * vecBallVel.^2;

    if options.plotKE

        figure;
        plot(vecTime, vecKE); hold on;
        hold on

        % markers for first and last contact
        xline(vecTime(idxFirstContact), '--w', 'first', ...
              'LabelVerticalAlignment','bottom');

        xline(vecTime(idxLastContact), '--c', 'last', ...
              'LabelVerticalAlignment','bottom');

        xline(scalTimeWaveArrivalTop, '--m', 'wave top', ...
              'LabelVerticalAlignment','bottom');
        title('$$', 'Interpreter', 'latex', 'FontSize', 20);
    end

%% kintetic energy before
    scalV_before  = vecBallVel(idxFirstContact);
    scalKE_before = 0.5 * scalMassBall * scalV_before^2;


%% Kinetic engery after
    % KE_after: velocity just after last contact
    idxAfterContact = min(idxLastContact + 1, numel(vecBallVel));
    scalV_after     = vecBallVel(idxAfterContact);
    scalKE_after    = 0.5 * scalMassBall * scalV_after^2;

    if isempty(scalV_before)
        info.vBefore = NaN;
    else
        info.vBefore = scalV_before;
    end
    if isempty(scalV_after)
        info.vAfter = NaN;
    else
        info.vAfter = scalV_after;
    end

    if options.verbose
        fprintf('[analysis] KE_before: %.4f\n', scalKE_before);
        fprintf('[analysis] KE_after:  %.4f\n', scalKE_after);
    end

    scalRatioKE = scalKE_after / scalKE_before;

%% contact time measured (first to last contact)

    if isempty(idxFirstContact) || isempty(idxLastContact)
        scalTauContact = NaN;
    else
        scalTauContact = .25*(vecTime(idxLastContact) - vecTime(idxFirstContact));
    end
    if options.verbose
        fprintf('[analysis] tau_contact: %.4f\n', scalTauContact);
    end

    scalTauContactTheory = 0.5 * pi / sqrt(scalSpringBall / scalMassBall);
    if options.verbose
        fprintf('[analysis] tau_theory:  %.4f\n', scalTauContactTheory);
    end

%% lambda
    scalLambdaTheory = 2*(scalNumPart-1)*scalDiamChain / (scalNatFreqChain*scalDiamChain*scalTauContactTheory);
    if options.verbose
        fprintf('[analysis] Lambda_theory:   %.4f\n', scalLambdaTheory);
    end

    % scalLambda_Measured = 2*(scalNumPart-1)*scalDiamChain / (scalWaveSpeed_Measured.*scalTauContact);
    % fprintf('[analysis] Lambda_measured: %.4f\n', scalLambda_Measured);

    % -----
    % For the master curve, use a fixed contact time tau_theory (ball-determined),
    % not the N-dependent scalTauContact, to mimic Eq. (2) in the paper.

    scalLambda_Measured = 2*(scalNumPart-1)*scalDiamChain / (scalWaveSpeed_Measured * scalTauContactTheory);
    if options.verbose
        fprintf('[analysis] Lambda_measured: %.4f\n', scalLambda_Measured);
    end
    % -----



    %% nested force law (contact springs)
    function vecForce = forceLaw(vecPosX_loc, vecSour_loc, vecDest_loc, vecDistRest_loc, vecSpringConst_loc)
        vecContDist = vecPosX_loc(vecDest_loc) - vecPosX_loc(vecSour_loc);
        vecDistCurr = abs(vecContDist);
        vecOverlapX = vecDistRest_loc - vecDistCurr;
        vecForceMag = -vecSpringConst_loc .* (vecDistRest_loc./vecDistCurr - 1) .* (vecOverlapX > 0);
        vecForce    = vecForceMag .* vecContDist;
    end
end

