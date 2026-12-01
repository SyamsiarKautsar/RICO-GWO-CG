function out = simulasiFSTC_multi(hasil, info, varargin)
% SIMULASIFSTC_MULTI  Closed-loop FSTC simulation of ALL packages for one
% schedule, driven directly by hasil (paths) and info (tstart, vscale) -- so
% the FSTC can be run for every saved schedule (Reviewer 1, point 1C).
%
% Plant, controller and integration are identical to
% modul_rev_4w_{4,6,8,10}pack_FSTC_optimasi.m:
%   - DC-motor current dynamics + 4-wheel omnidirectional mechanics,
%   - FSTC: sigma = a*e + b*e_dot (a = 3, b = 0.2), saturated to [-1,1],
%     u = FIS(sigma) per axis, |u| <= 30, |V| <= 12 V,
%   - explicit Euler, dt = 1 ms,
%   - reference = constant-speed polyline through the RAW Q-learning cell
%     centres, tf_i = (L_i[cm]/40)/vscale_i = Tnom_i/vscale_i, delay tstart_i.
%
% Options (name/value)
%   'fis'             FIS object, file name, or function handle sigma -> u
%                     (default 'sugenotype1_FTSC.fis')
%   'fisLUT'          true: tabulate the SISO FIS once on [-1,1] and use
%                     linear interpolation (large speed-up; max deviation is
%                     reported in out.lutMaxErr). Default true.
%   'nLUT'            LUT size (default 4001)
%   'dt'              Euler step [s] (default 1e-3)
%   'tTail'           extra simulated time after the makespan [s] (default 1)
%   'holdBeforeStart' true (default): reference velocity is ZERO before
%                     tstart_i, i.e. the package waits at rest.
%                     false: reproduces the original scripts, where
%                     ref_d1(0) = vref*uhat(1) is non-zero before tstart, so
%                     a waiting package creeps forward by about
%                     b*vref/a (up to ~3.7 cm) before it is dispatched.
%   'exitTol'         distance to the exit cell centre [m] at which a package
%                     is considered removed (arrival window), default 0.02
%
% Output (positions in CELL units of hasil.pathX/pathY, i.e. x_cell = x_m/0.2)
%   out.t                1 x T time vector [s]
%   out.X, out.Y         n x T actual positions (cell), always defined
%   out.XrefF, YrefF     n x T FSTC reference (raw polyline) positions (cell)
%   out.EX, out.EY       n x T FSTC tracking error r - p [m] (as in the scripts)
%   out.presRef          n x T  tstart_i <= t <= finish_i  (scheduler window)
%   out.presArr          n x T  tstart_i <= t <= tArrive_i (package removed
%                               only after it actually reaches the exit)
%   out.tArrive          n x 1  arrival time (Inf if not reached in horizon)
%   out.lagAtFinish_cm   n x 1  distance to exit at t = finish_i
%   out.rmse_cm, out.maxErr_cm  n x 1, within the scheduler window
%   out.lutMaxErr        max |LUT - FIS| on a test grid (NaN if no LUT)

    o.fis = 'sugenotype1_FTSC.fis';
    o.fisLUT = true; o.nLUT = 4001;
    o.dt = 1e-3; o.tTail = 1.0;
    o.holdBeforeStart = true;
    o.exitTol = 0.02;
    for k = 1:2:numel(varargin)
        o.(varargin{k}) = varargin{k+1};
    end

    %% ---- FIS ----
    out.lutMaxErr = NaN;
    if isa(o.fis, 'function_handle')
        fisFun = o.fis;
    else
        if ischar(o.fis) || isstring(o.fis)
            fisObj = readfis(char(o.fis));
        else
            fisObj = o.fis;
        end
        if o.fisLUT
            sg = linspace(-1, 1, o.nLUT)';
            lut = evalfis(fisObj, sg);
            fisFun = @(s) interp1(sg, lut, s, 'linear');
            sc = linspace(-1, 1, 1999)';
            out.lutMaxErr = max(abs(evalfis(fisObj, sc) - fisFun(sc)));
        else
            fisFun = @(s) evalfis(fisObj, s);
        end
    end

    %% ---- plant parameters (identical to the FSTC scripts) ----
    rW = 0.048; IW = 4.5e-5; zeta = 0.3; Ra = 1e-1; La = 1e-3;
    Kb = 4.5e-2; Kt = 7e-2; mu = 98.0; Vsat = 12; u_sat = 30;
    ax = 3; bx = 0.2; ay = 3; by = 0.2;
    B = [-sqrt(2)/2, -sqrt(2)/2, +sqrt(2)/2, +sqrt(2)/2;
         +sqrt(2)/2, -sqrt(2)/2, -sqrt(2)/2, +sqrt(2)/2];
    ang = deg2rad([45 135 225 315]);
    C = [-sin(ang(1)) cos(ang(1));
         -sin(ang(2)) cos(ang(2));
         -sin(ang(3)) cos(ang(3));
         -sin(ang(4)) cos(ang(4))] / 2;
    Twheel = B.';
    M1 = (IW/rW^2)*(B*C);
    D1 = (zeta/rW^2)*(B*C);
    Gi = (Kt/rW)*B;

    n = hasil.n;
    nm = zeros(n,1); AeqInv = cell(n,1); Dm = cell(n,1);
    for i = 1:n
        switch hasil.sizes(i)
            case 1, m = 1.0; nm(i) = 1;    % S: 22 x 22 cm
            case 3, m = 2.0; nm(i) = 2;    % M: 42 x 22 cm
            otherwise, error('Unknown package size code %d', hasil.sizes(i));
        end
        AeqInv{i} = inv(m*eye(2) + nm(i)*M1);
        Dm{i} = nm(i)*D1 + mu*eye(2);
    end

    %% ---- references (raw polyline, metres) ----
    R = struct('P',{},'cumL',{},'uhat',{},'vref',{},'tf',{},'td',{});
    for i = 1:n
        P = (20*hasil.paths{i} - 10)/100;                  % cell centres [m]
        P = P([true; any(diff(P,1,1) ~= 0, 2)], :);
        dP = diff(P,1,1); segL = sqrt(sum(dP.^2,2));
        R(i).P = P;
        R(i).cumL = [0; cumsum(segL)];
        R(i).uhat = dP./segL;
        R(i).tf = info.Tnom(i)/info.vscale(i);
        R(i).vref = R(i).cumL(end)/R(i).tf;
        R(i).td = info.tstart(i);
    end

    %% ---- time grid ----
    dt = o.dt;
    tEnd = info.makespan + o.tTail;
    T = floor(tEnd/dt) + 1;
    t = zeros(1,T);

    POS = zeros(n,2); VEL = zeros(n,2); CUR = zeros(n,4);
    for i = 1:n; POS(i,:) = R(i).P(1,:); end

    Xm = zeros(n,T); Ym = zeros(n,T);
    XrF = zeros(n,T); YrF = zeros(n,T);
    EX = zeros(n,T); EY = zeros(n,T);
    Xm(:,1) = POS(:,1); Ym(:,1) = POS(:,2);

    r = zeros(n,2); rd = zeros(n,2);
    for k = 1:T
        tk = t(k);
        % --- reference of every package at tk ---
        for i = 1:n
            if tk < R(i).td
                r(i,:) = R(i).P(1,:);
                if o.holdBeforeStart
                    rd(i,:) = 0;
                else
                    rd(i,:) = R(i).vref*R(i).uhat(1,:);   % original scripts
                end
            else
                tsc = (tk - R(i).td)*(R(i).tf - 0)/((R(i).tf + R(i).td) - R(i).td) + 0;
                [r(i,:), rd(i,:)] = polyRef(tsc, R(i));
            end
        end
        XrF(:,k) = r(:,1); YrF(:,k) = r(:,2);
        E  = r - POS;
        EX(:,k) = E(:,1); EY(:,k) = E(:,2);
        if k == T; break; end

        Ev = rd - VEL;
        sig = [min(max(ax*E(:,1) + bx*Ev(:,1), -1), 1), ...
               min(max(ay*E(:,2) + by*Ev(:,2), -1), 1)];
        u = reshape(fisFun(sig(:)), n, 2);
        u = min(max(u, -u_sat), u_sat);
        V = min(max(u*Twheel.', -Vsat), Vsat);              % n x 4
        omega = (VEL*C.')/rW;                               % n x 4
        dI = (V - Ra*CUR - Kb*omega)/La;
        A = zeros(n,2);
        for i = 1:n
            A(i,:) = (AeqInv{i}*(Gi*(nm(i)*CUR(i,:).') - Dm{i}*VEL(i,:).')).';
        end
        POS = POS + dt*VEL;
        VEL = VEL + dt*A;
        CUR = CUR + dt*dI;
        t(k+1) = tk + dt;
        Xm(:,k+1) = POS(:,1); Ym(:,k+1) = POS(:,2);
    end

    %% ---- presence windows, arrival, error statistics ----
    finish = info.tstart(:) + info.Tnom(:)./info.vscale(:);
    presRef = false(n,T); presArr = false(n,T);
    tArrive = inf(n,1); lag = zeros(n,1);
    rmse = zeros(n,1); emax = zeros(n,1);
    for i = 1:n
        presRef(i,:) = t >= info.tstart(i) & t <= finish(i);
        dEnd = hypot(Xm(i,:) - R(i).P(end,1), Ym(i,:) - R(i).P(end,2));
        kf = find(t >= finish(i), 1, 'first');
        if isempty(kf); kf = T; end
        lag(i) = 100*dEnd(kf);
        ka = find(t >= finish(i) & dEnd <= o.exitTol, 1, 'first');
        if ~isempty(ka); tArrive(i) = t(ka); end
        presArr(i,:) = t >= info.tstart(i) & t <= tArrive(i);
        e = hypot(EX(i,presRef(i,:)), EY(i,presRef(i,:)));
        rmse(i) = 100*sqrt(mean(e.^2));
        emax(i) = 100*max(e);
    end

    out.t = t;
    out.X = Xm/0.2;  out.Y = Ym/0.2;          % metres -> pathX cell frame
    out.XrefF = XrF/0.2; out.YrefF = YrF/0.2;
    out.EX = EX; out.EY = EY;
    out.presRef = presRef; out.presArr = presArr;
    out.tArrive = tArrive; out.finish = finish;
    out.lagAtFinish_cm = lag;
    out.rmse_cm = rmse; out.maxErr_cm = emax;
    out.options = o;
end


function [xy, vxy] = polyRef(tq, R)
% Same as poly_pos / poly_vel in the FSTC scripts.
    tq = max(0, min(R.tf, tq));
    s = R.vref*tq;
    if s >= R.cumL(end)
        xy = R.P(end,:); vxy = [0 0];
        return;
    end
    i = find(R.cumL <= s, 1, 'last');
    if i == numel(R.cumL); i = i - 1; end
    xy  = R.P(i,:) + (s - R.cumL(i))*R.uhat(i,:);
    vxy = R.vref*R.uhat(i,:);
end
