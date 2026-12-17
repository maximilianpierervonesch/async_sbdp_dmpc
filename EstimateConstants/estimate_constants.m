clear; clc; close all

plot_on = false;
export  = true;

%% Problem setup

T  = 3;      % MPC prediction horizon
Tf = 3;      % Closed-loop simulation horizon

N  = 90;     % Number of discretization intervals (T/N must divide dt_mpc)
dt = T/N;    % Integration / OCP discretization step

nx = 1;      % States per agent  (the stacking below assumes nx = nu = 1)
nu = 1;      % Inputs per agent
M  = 3;      % Number of agents

cpl = 1;     % Coupling strength

% Norm ||.||_b on the stacked state. With scalar agents the block
% (max over agents) norm is the infinity norm. 
nb   = @(x) norm(x(:),inf);
% ||.||_{b,inf} for trajectories stored as (components x time): sup over
% time of the block norm = largest absolute entry.
nbi  = @(A) max(abs(A(:)));

% Ratios with denominators below this threshold are discarded (solver
% tolerance dominates near the origin and inflates/deflates the ratios).
tol_den = 1e-6;

%% Inputs for the Lemma 4 / Lemma 5 radii and the iteration bounds

% Level set constant alpha of X_alpha [] -> max_i V(x0_i), i.e. the
% smallest level set containing all sampled trajectories.
alpha_level = [];

% Convergence radius r1 of Lemma 1 / Theorem 1. 
% [] -> largest warm-start error e^0 observed in the
% SBDP runs (an empirical proxy, like the other constants). Replace it by
% your own value if solve_distributed_ocp / your analysis provides one.
r1 = [];

% Iteration counts and degree of asynchronism
q_bar_sync  = 7;      % synchronous iterations per MPC step (s = 1, d = 0)
q_bar_async = 21;     % global per-agent iterations in the HIL runs
s_plus_d    = 1;      % s + d used for the scaled bounds q1, q2

% Contraction factor C_hat estimated from the asynchronous (HIL) runs,
% e^q <= C^{-1} C_hat^q e^0 (Sec. 5). NaN -> asynchronous bound via C_hat
% is skipped.
C_hat = 0.58;

%% Initial conditions used for constant estimation

x01 = [0.75; 0.5; 0.25];
x02 = -[0.75; 0.5; 0.25];
x03 = [0.5; 0; 0.5];
x04 = [0; 0.5; 0];
x05 = [0.1; 0.4; 0.8];

x0_list = {x01,x02,x03,x04,x05};
nScen   = numel(x0_list);

%% Storage for estimated proof constants

a1_scen = zeros(nScen,1);
a2_scen = zeros(nScen,1);
a3_scen = zeros(nScen,1);

L_V_scen      = zeros(nScen,1);   % Lipschitz constant of V
L_V_sqrt_scen = zeros(nScen,1);   % Lipschitz constant of sqrt(V)

L_u_scen = zeros(nScen,1);
L_p_scen = zeros(nScen,1);

C_SBDP_scen = zeros(nScen,1);
L_SBDP_scen = zeros(nScen,1);

alpha_mpc_scen = zeros(nScen,1);  % Reble & Allgoewer (2012) contraction rate
Dt_scen        = zeros(nScen,1);  % MPC sampling time actually applied
V0_scen        = zeros(nScen,1);  % V(x0)

e0_max_scen    = zeros(nScen,1);  % largest warm-start error e^0
eq_max_scen    = zeros(nScen,1);  % largest error after SBDP e^{q_bar}
Vsb_max_scen   = zeros(nScen,1);  % largest V along the SBDP closed loop
b1p_emp_scen   = zeros(nScen,1);  % empirical ||x+ - x+*|| / e^{q_bar}  (vs b1')

eq_traj  = cell(nScen,1);         % e^{q_bar}(x_k) along the SBDP loop
Vsb_traj = cell(nScen,1);         % V(x_k) along the SBDP loop

%% Estimate constants for each initial condition

for i = 1:nScen

    x0 = x0_list{i};

    %% Controllability assumption (Reble & Allgoewer 2012) and sampling time
    [alpha_mpc,dt_mpc] = check_controllability(x0,cpl,Tf,dt);
    alpha_mpc_scen(i) = alpha_mpc;

    %% MPC parameters
    Nm = round(dt_mpc/dt);        % integration steps per MPC interval
    Dt = Nm*dt;                   % sampling time that is actually applied
    if abs(Dt - dt_mpc) > 1e-9
        warning(['dt_mpc = %.4g is not a multiple of dt = %.4g. The plant is ' ...
            'propagated over Nm*dt = %.4g, and this value is used in b1'', b2'' ' ...
            'and a3. Choose N so that T/N divides dt_mpc (e.g. N = 30 or 300).'], ...
            dt_mpc, dt, Dt);
    end
    Dt_scen(i) = Dt;
    Nsim = round(Tf/Dt);          % number of MPC updates

    %% Storage: centralized (optimal) MPC closed loop
    Xcl  = zeros(M,Nsim+1);
    Ucl  = zeros(M,Nsim);
    Vcl  = zeros(1,Nsim+1);       % V(x_k), k = 1..Nsim+1
    xnorm   = zeros(1,Nsim+1);    % ||x_k||
    dx_norm = zeros(1,Nsim);      % ||x_{k+1} - x_k||
    U_diff  = zeros(1,Nsim);      % ||u*(.;x_{k+1}) - u*(.;x_k)||_{b,inf}
    P_diff  = zeros(1,Nsim);      % ||p*(.;x_{k+1}) - p*(.;x_k)||_{b,inf}

    %% Storage: SBDP (inexact DMPC) closed loop
    Xcl_SBDP  = zeros(M,Nsim+1);
    Ucl_SBDP  = zeros(M,Nsim);
    Vsb       = zeros(1,Nsim+1);  % V(x_k) along SBDP loop
    C_SBDP_cl = zeros(1,Nsim);
    L_SBDP_cl = zeros(1,Nsim);
    e0_cl     = zeros(1,Nsim);    % e^0(x_k)      = ||p^0 - p*(.;x_k)||_{b,inf}
    eq_cl     = zeros(1,Nsim);    % e^{q_bar}(x_k) = ||p^q - p*(.;x_k)||_{b,inf}
    dplus     = zeros(1,Nsim);    % ||x+ - x+*||, same start x_k  (19a)
    V_plus_star = zeros(1,Nsim);  % V(x+*)

    Xcl(:,1)      = x0;
    Xcl_SBDP(:,1) = x0;

    %% Initial guess for SBDP (cold start p^0 = p*(.;0) = 0)
    x_warm = zeros(M*nx,N+1);
    u_warm = zeros(M*nu,N);
    l_warm = zeros(M*nx,N+1);

    %% ---------------- Centralized MPC closed loop ----------------
    for k = 1:Nsim

        xk = Xcl(:,k);

        [X1p,X2p,X3p,U1p,U2p,U3p,L1p,L2p,L3p,V] = ...
            solve_central_ocp(cpl,xk,N,dt);

        % Uniform layout: rows = agents/components, columns = time
        U = agentmat(U1p,U2p,U3p);
        P = agentmat(X1p,X2p,X3p,L1p,L2p,L3p);

        if k > 1
            % pairs (x_{k-1}, x_k): normalised by dx_norm(k-1) = ||x_k - x_{k-1}||
            U_diff(k-1) = nbi(U - U_prev);
            P_diff(k-1) = pnorm(P - P_prev);
        end
        U_prev = U;
        P_prev = P;

        % Apply first Nm samples of the optimal input
        x = propagate(xk, U(:,1:Nm), dt, cpl);

        Xcl(:,k+1) = x;
        Ucl(:,k)   = U(:,1);
        Vcl(k)     = V;
        xnorm(k)   = nb(xk);
        dx_norm(k) = nb(x - xk);
    end
    % Value function at the last state (needed for the last decrease/pair)
    [~,~,~,~,~,~,~,~,~,Vcl(Nsim+1)] = solve_central_ocp(cpl,Xcl(:,Nsim+1),N,dt);
    xnorm(Nsim+1) = nb(Xcl(:,Nsim+1));

    %% ---------------- SBDP (inexact DMPC) closed loop ----------------
    for k = 1:Nsim

        xk = Xcl_SBDP(:,k);

        % Exact solution at the SAME state (reference for the error e)
        [X1ref,X2ref,X3ref,U1ref,U2ref,U3ref,L1ref,L2ref,L3ref,Vref] = ...
            solve_central_ocp(cpl,xk,N,dt);

        U_ref = [U1ref,U2ref,U3ref];               % layout expected by helper
        P_ref = [X1ref,X2ref,X3ref,L1ref,L2ref,L3ref];
        Uref_m = agentmat(U1ref,U2ref,U3ref);      % uniform layout for norms
        Pref_m = agentmat(X1ref,X2ref,X3ref,L1ref,L2ref,L3ref);

        Vsb(k) = Vref;

        % Warm-start error e^0(x_k) (warm start p^0(xi+) = p^{q}(xi))
        e0_cl(k) = pnorm([x_warm; l_warm] - Pref_m);

        [X1_SBDP,X2_SBDP,X3_SBDP, ...
            U1_SBDP,U2_SBDP,U3_SBDP, ...
            L1_SBDP,L2_SBDP,L3_SBDP, ...
            ~,C_SBDP_k,L_SBDP_k] = ...
            solve_distributed_ocp( ...
            cpl,xk,x_warm,u_warm,l_warm, ...
            P_ref,U_ref,N,dt);

        % Warm start for the next MPC step (same layout as the cold start)
        x_warm = agentmat(X1_SBDP,X2_SBDP,X3_SBDP);
        u_warm = agentmat(U1_SBDP,U2_SBDP,U3_SBDP);
        l_warm = agentmat(L1_SBDP,L2_SBDP,L3_SBDP);

        % Optimizer error after q_bar iterations, against p*(.;x_k) at the
        % SAME state x_k (not against the centralized loop's state)
        eq_cl(k) = pnorm([x_warm; l_warm] - Pref_m);

        % Plant under SBDP input, and under the exact input from the same x_k
        x_plus      = propagate(xk, u_warm(:,1:Nm), dt, cpl);
        x_plus_star = propagate(xk, Uref_m(:,1:Nm), dt, cpl);

        Xcl_SBDP(:,k+1) = x_plus;
        Ucl_SBDP(:,k)   = u_warm(:,1);

        dplus(k) = nb(x_plus - x_plus_star);
        [~,~,~,~,~,~,~,~,~,V_plus_star(k)] = solve_central_ocp(cpl,x_plus_star,N,dt);

        C_SBDP_cl(k) = C_SBDP_k;
        L_SBDP_cl(k) = L_SBDP_k;
    end
    [~,~,~,~,~,~,~,~,~,Vsb(Nsim+1)] = solve_central_ocp(cpl,Xcl_SBDP(:,Nsim+1),N,dt);

    %% Plot MPC closed loop (optional)
    if plot_on
        t_x = (0:Nsim)*Dt;
        t_u = (0:Nsim-1)*Dt;
        figure
        subplot(4,1,1)
        plot(t_x,Xcl(1,:),t_x,Xcl(2,:),t_x,Xcl(3,:),'LineWidth',2)
        ylabel('States'); legend('x_1','x_2','x_3')
        subplot(4,1,2); stairs(t_u,Ucl(1,:),'LineWidth',2); ylabel('u_1')
        subplot(4,1,3); stairs(t_u,Ucl(2,:),'LineWidth',2); ylabel('u_2')
        subplot(4,1,4); stairs(t_u,Ucl(3,:),'LineWidth',2); ylabel('u_3')
        xlabel('time')
    end

    %% =========================
    %  Constant estimation
    %% =========================

    %% Assumption 3
    m = xnorm > tol_den;
    a1_scen(i) = min(Vcl(m) ./ xnorm(m).^2);
    a2_scen(i) = max(Vcl(m) ./ xnorm(m).^2);

    m = xnorm(1:Nsim) > tol_den;
    dec = Vcl(1:Nsim) - Vcl(2:Nsim+1);                 % V(x_k) - V(x_{k+1})
    a3_scen(i) = min(dec(m) ./ xnorm(m).^2);

    V0_scen(i) = Vcl(1);

    %% Lipschitz constants of V and sqrt(V) 
    % Sample pairs (xi, xi'):
    %  (a) consecutive closed-loop states (x_k, x_{k+1}),
    %  (b) the pair (x+, x+*) from the same x_k
    %    
    %  (c) (0, x_k) with V(0) = 0; this enforces Lb_V >= sqrt(a1).
    num_V  = [abs(Vcl(2:end) - Vcl(1:end-1)), ...
              abs(Vsb(2:end) - V_plus_star), ...
              Vcl];
    num_sV = [abs(sqrt(Vcl(2:end)) - sqrt(Vcl(1:end-1))), ...
              abs(sqrt(Vsb(2:end)) - sqrt(V_plus_star)), ...
              sqrt(Vcl)];
    den    = [dx_norm, dplus, xnorm];
    m = den > tol_den;
    L_V_scen(i)      = max(num_V(m)  ./ den(m));
    L_V_sqrt_scen(i) = max(num_sV(m) ./ den(m));

    %% Assumption 4: sensitivity of u*, p* w.r.t. the initial state
    % U_diff(j), P_diff(j) belong to the pair (x_j, x_{j+1}), j = 1..Nsim-1
    m = dx_norm(1:Nsim-1) > tol_den;
    L_u_scen(i) = max(U_diff(m) ./ dx_norm(m));
    L_p_scen(i) = max(P_diff(m) ./ dx_norm(m));

    %% SBDP contraction / Lipschitz estimates (from solve_distributed_ocp)
    C_SBDP_scen(i) = max(C_SBDP_cl);
    L_SBDP_scen(i) = max(L_SBDP_cl);

    %% Optimizer errors along the SBDP loop
    e0_max_scen(i)  = max(e0_cl);
    eq_max_scen(i)  = max(eq_cl);
    Vsb_max_scen(i) = max(Vsb);
    eq_traj{i}  = eq_cl;
    Vsb_traj{i} = Vsb;

    m = eq_cl > tol_den;
    if any(m)
        b1p_emp_scen(i) = max(dplus(m) ./ eq_cl(m));
    end
end

%% ============================================================
%  Worst-case constants over all scenarios
%% ============================================================

if max(Dt_scen) - min(Dt_scen) > 1e-12
    error('check_controllability returned different sampling times per scenario.');
end
Dt = Dt_scen(1);

a1 = min(a1_scen);
a2 = max(a2_scen);
a3 = min(a3_scen);

L_V      = max(L_V_scen);
L_V_sqrt = max(L_V_sqrt_scen);

L_u = max(L_u_scen);
L_p = max(L_p_scen);

C_SBDP = max(C_SBDP_scen);
L_SBDP = max(L_SBDP_scen);

alpha_mpc = min(alpha_mpc_scen);

%% Lipschitz constants of f: sup of the Jacobian norm over |x_i| <= 1,
%  |u_i| <= 2 (the induced inf-norm matches ||.||_b). For this model the
%  result is L_f,x = cpl * max_i |N_i| and L_f,u = 1.
[L_f_x, L_f_u] = lipschitz_f(@(x,u) dynamics(x,u,cpl), M, 1, 11);

%% Sanity checks
if a3 >= 1 || a3 <= 0
    warning('a3 = %.3g violates 0 < a3 < 1 (Assumption 3).', a3);
end
if L_V_sqrt < sqrt(a1) - 1e-12
    warning('Lb_V = %.3g < sqrt(a1) = %.3g is inconsistent with (17a).', L_V_sqrt, sqrt(a1));
end
if C_SBDP >= 1
    warning('C = %.3g >= 1: no contraction, the iteration bounds are infinite.', C_SBDP);
end

%% Lemma 2: Gronwall-type bounds (with the applied sampling time Dt)
b1_prime = Dt * L_f_u * L_SBDP * exp(Dt * L_f_x);
b2_prime = Dt * (L_f_x + L_f_u * L_u) * exp(Dt * L_f_x);

%% Lemma 3, Lemma 6, Lemma 4 
b1     = L_V      * b1_prime;          % Lemma 3, 
b1_bar = L_V_sqrt * b1_prime;          % Lemma 6,
b2     = L_p * b2_prime / sqrt(a1);    % Lemma 4
b3     = 1 + L_p * b1_prime;           % Lemma 4

a       = a3 / a2;
a_tilde = 1 - sqrt(1 - a);

%% Radii (Lemma 4 and Lemma 5)
if isempty(alpha_level)
    alpha_level = max(V0_scen);
end
if isempty(r1)
    r1 = max(e0_max_scen);
    r1_source = 'max observed warm-start error e^0 (empirical proxy)';
else
    r1_source = 'user input';
end

alpha_bar = min(alpha_level, a1 * (r1 / (2 * L_p * b2_prime))^2);
r2        = (r1 - L_p * b2_prime * sqrt(alpha_bar / a1)) / (1 + L_p * b1_prime);
r         = min(alpha_bar * a3 / (b1 * a2), r2);

%% Check whether the sampled SBDP closed-loop trajectories lie in Gamma
in_Gamma = all(cellfun(@(v,e) all(v(1:end-1) <= alpha_bar) && all(e <= r), ...
    Vsb_traj, eq_traj));

%% Iteration bounds per unit of (s+d)
ratio_q1 = r / (b2 * sqrt(alpha_bar) + b3 * r);
ratio_q2 = a_tilde / (a_tilde * b3 + b1_bar * b2);

q1_unit = iter_bound(ratio_q1, C_SBDP);       % q1 for s + d = 1
q2_unit = iter_bound(ratio_q2, C_SBDP);       % q2 for s + d = 1

q1 = q1_unit * s_plus_d;
q2 = q2_unit * s_plus_d;
q  = q2;                                      % name kept for compatibility

% Largest s + d still certified by the iteration counts
spd_max_sync  = floor_strict(q_bar_sync  / max(q1_unit, q2_unit));
spd_max_async = floor_strict(q_bar_async / max(q1_unit, q2_unit));

% Asynchronous bounds with C_hat from the HIL runs:
% e^q <= C^{-1} C_hat^q e^0  =>  need C^{-1} C_hat^q <= ratio
if ~isnan(C_hat) && C_hat > 0 && C_hat < 1
    q1_async = log(C_SBDP * ratio_q1) / log(C_hat);
    q2_async = log(C_SBDP * ratio_q2) / log(C_hat);
else
    q1_async = NaN;
    q2_async = NaN;
end

%% Report
fprintf('\n--- Constants (worst case over %d initial conditions) ---\n', nScen);
fprintf('Dt = %.4g   alpha_mpc = %.4g\n', Dt, alpha_mpc);
fprintf('a1 = %.4g  a2 = %.4g  a3 = %.4g  (a = %.4g, a_tilde = %.4g)\n', a1, a2, a3, a, a_tilde);
fprintf('L_p = %.4g  L_u = %.4g  L_f,x = %.4g  L_f,u = %.4g\n', L_p, L_u, L_f_x, L_f_u);
fprintf('L_V = %.4g  Lb_V = %.4g  (sqrt(a1) = %.4g is a lower bound for Lb_V)\n', L_V, L_V_sqrt, sqrt(a1));
fprintf('C = %.4g  L = %.4g\n', C_SBDP, L_SBDP);
fprintf('b1'' = %.4g (empirical max %.4g)  b2'' = %.4g\n', b1_prime, max(b1p_emp_scen), b2_prime);
fprintf('b1 = %.4g  b1_bar = %.4g  b2 = %.4g  b3 = %.4g\n', b1, b1_bar, b2, b3);
fprintf('alpha = %.4g  r1 = %.4g [%s]\n', alpha_level, r1, r1_source);
fprintf('alpha_bar = %.4g  r2 = %.4g  r = %.4g\n', alpha_bar, r2, r);
fprintf('q1 = %.4g (s+d)   q2 = %.4g (s+d)\n', q1_unit, q2_unit);
fprintf('q_bar = %d certifies s+d <= %d (synchronous needs s+d = 1)\n', q_bar_sync, spd_max_sync);
fprintf('q_bar = %d certifies s+d <= %d\n', q_bar_async, spd_max_async);
if ~isnan(C_hat)
    fprintf('With C_hat = %.4g: q1 = %.4g, q2 = %.4g (compare with q_bar = %d)\n', ...
        C_hat, q1_async, q2_async, q_bar_async);
end
fprintf('max e^0 = %.4g  max e^q = %.4g  max V (SBDP loop) = %.4g\n', ...
    max(e0_max_scen), max(eq_max_scen), max(Vsb_max_scen));
fprintf('SBDP trajectories stay in Gamma: %d\n', in_Gamma);

%% Export
if export
    results = struct();

    results.a1_scen = a1_scen;  results.a2_scen = a2_scen;  results.a3_scen = a3_scen;
    results.L_V_scen = L_V_scen;  results.L_V_sqrt_scen = L_V_sqrt_scen;
    results.L_u_scen = L_u_scen;  results.L_p_scen = L_p_scen;
    results.C_SBDP_scen = C_SBDP_scen;  results.L_SBDP_scen = L_SBDP_scen;
    results.alpha_mpc_scen = alpha_mpc_scen;
    results.e0_max_scen = e0_max_scen;  results.eq_max_scen = eq_max_scen;
    results.b1p_emp_scen = b1p_emp_scen;

    results.a1 = a1;  results.a2 = a2;  results.a3 = a3;
    results.L_V = L_V;  results.L_V_sqrt = L_V_sqrt;
    results.L_f_x = L_f_x;  results.L_f_u = L_f_u;
    results.L_u = L_u;  results.L_p = L_p;
    results.C_SBDP = C_SBDP;  results.L_SBDP = L_SBDP;
    results.alpha_mpc = alpha_mpc;

    results.b1_prime = b1_prime;  results.b2_prime = b2_prime;
    results.b1 = b1;  results.b1_bar = b1_bar;  results.b2 = b2;  results.b3 = b3;
    results.a = a;  results.a_tilde = a_tilde;

    results.alpha_level = alpha_level;  results.r1 = r1;  results.r1_source = r1_source;
    results.alpha_bar = alpha_bar;  results.r2 = r2;  results.r = r;

    results.q1_unit = q1_unit;  results.q2_unit = q2_unit;
    results.s_plus_d = s_plus_d;  results.q1 = q1;  results.q2 = q2;  results.q = q;
    results.C_hat = C_hat;  results.q1_async = q1_async;  results.q2_async = q2_async;
    results.in_Gamma = in_Gamma;

    results.dt = dt;  results.dt_mpc = Dt;  results.T = T;  results.Tf = Tf;

    save('dmcp_sbdp_constants.mat','results');
end

%% ============================================================
%  Local functions
%% ============================================================

function A = agentmat(varargin)
% Stack per-agent trajectories as rows (components x time), regardless of
% whether the helpers return row or column vectors. Assumes nx = nu = 1.
rows = cellfun(@(v) reshape(v,1,[]), varargin, 'UniformOutput', false);
A = vertcat(rows{:});
end

function n = pnorm(A)
% ||.||_{b,inf} for p = (x, lambda): sup over time and max over agents of
% the 2-norm of [x_i; lambda_i]. Rows of A: x_1..x_3, lambda_1..lambda_3.
n = max(max(sqrt(A(1:3,:).^2 + A(4:6,:).^2)));
end

function x = propagate(x, Useg, dt, cpl)
% Forward Euler over the applied input samples (columns of Useg).
for j = 1:size(Useg,2)
    x = x + dt * dynamics(x, Useg(:,j), cpl);
end
end

function q = iter_bound(ratio, C)
% q = 1 + log_C(ratio); Inf if the bound is not defined.
if ratio <= 0 || C <= 0 || C >= 1
    q = Inf;
else
    q = 1 + log(ratio) / log(C);
end
end

function n = floor_strict(v)
% Largest integer n with n < v (strict inequality q_bar > q(s+d)).
n = ceil(v) - 1;
end

function [Lx, Lu] = lipschitz_f(f, n, xmax, ng)
% Sup of the induced inf-norm of df/dx and df/du on a grid (central
% differences). f is affine in u here, so df/du is evaluated at u = 0.
g  = linspace(-xmax, xmax, ng);
G  = cell(1,n);
[G{:}] = ndgrid(g);
X  = cell2mat(cellfun(@(c) c(:), G, 'UniformOutput', false))';
h  = 1e-6;
Lx = 0;  Lu = 0;
for p = 1:size(X,2)
    x = X(:,p);
    u = zeros(n,1);
    Jx = zeros(n);  Ju = zeros(n);
    for c = 1:n
        e = zeros(n,1);  e(c) = h;
        Jx(:,c) = (f(x+e,u) - f(x-e,u)) / (2*h);
        Ju(:,c) = (f(x,u+e) - f(x,u-e)) / (2*h);
    end
    Lx = max(Lx, norm(Jx, inf));
    Lu = max(Lu, norm(Ju, inf));
end
end
