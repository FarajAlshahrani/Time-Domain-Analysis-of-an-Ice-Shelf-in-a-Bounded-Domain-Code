%% ========================================================================
%  Master Script: Time-Domain Analysis of an Ice Shelf in a Bounded Domain
%  Author: Faraj Alshahrani  |  The University of Newcastle, Australia
%  ========================================================================
clear; clc; close all;

%% =======================
% Parameters
%% =======================
H_1 = 300;           % Water depth (m)
L   = 1e4;           % Length scale (m)
E   = 11e9;          % Young's modulus (Pa)
p_i = 922.5;         % Density of ice (kg/m^3)
p_w = 1025;          % Density of water (kg/m^3)
v   = 0.33;          % Poisson's ratio
g   = 9.81;          % Gravity (m/s^2)

omega = linspace(0, 1, 5000); % Frequency range (rad/s)

N = 10001;           % Should be odd
x = linspace(-L, L, N);
delta_x = (x(2)-x(1))/L;
x = x(1:end-1) + delta_x/2;

%% =======================
% Paths
%% =======================
base_path   = '/Users/f16/Library/CloudStorage/OneDrive-TheUniversityOfNewcastle/JFM Paper1/';
figures_dir = fullfile(base_path,'Figures');
movies_dir  = fullfile(base_path,'Movies');
paths = {figures_dir, movies_dir};
cellfun(@(p) exist(p,'dir') || mkdir(p), paths);

letters = 'abcdefghijklmnopqrstuvwxyz';

%% =======================
% FIG 2(a-f): Modes for h = [30 50 100 150 200 250]
%% =======================
h_values = [30, 50, 100, 150, 200, 250];

for i = 1:length(h_values)
    h = h_values(i);

    H_2 = H_1 - ((p_i/p_w)*h);
    D   = (E * h^3) / (12 * (1 - v^2));

    Eigenvalues = compute_eigenvalues_values_F2(H_1,H_2, h, L, E, omega);
    NM = length(Eigenvalues);
    Eigenvalues = Eigenvalues(1:NM);

    [phi, w, w2, w3, w4] = All_fun_F2(Eigenvalues, H_1, H_2, h, E, L, x, NM);

    % Static mode
    [phi_0,w_0,w2_0,w3_0,w4_0] = Static_Mode(L,x,p_w,g,D);
    phi(:,1)=phi_0; w(:,1)=w_0; w2(:,1)=w2_0; w3(:,1)=w3_0; w4(:,1)=w4_0;

    % Plot modes
    f = figure('Visible','on');
    hold on;
    legend_handles = gobjects(1, 5);
    for m = 1:5
        legend_handles(m) = plot(x(x < 0)/L, real(w(x < 0, m)), 'LineWidth', 2);
        plot(x(x >= 0)/L, real(w(x >= 0, m)), ...
            'LineWidth', 5, 'Color', legend_handles(m).Color);
    end
    hold off;

    xlabel('$$x/L\;$$', 'FontSize', 20, 'Interpreter', 'latex');
    ylabel('$$w_n(x)\;(\mathrm{m})$$', 'FontSize', 20, 'Interpreter', 'latex');
    ylim([-1.2, 1.2]);
    legend(legend_handles, {'Mode 0', 'Mode 1', 'Mode 2', 'Mode 3', 'Mode 4'}, ...
        'Location', 'southeast', 'FontSize', 15, 'Interpreter', 'latex');
    set(gca, 'FontSize', 20);

    % Save Fig2a..Fig2f (EPS)
    out_eps = fullfile(figures_dir, sprintf('fig2%c.eps', letters(i)));
    set(f,'Renderer','painters');
    print(f, out_eps, '-depsc2');
    close(f);
end

%% =======================
% Time-domain settings
%% =======================
t_figs  = [0, 100, 200, 300, 400, 500];   % a-f
t_movie = linspace(0, 500, 250);

%% =======================
% h cases -> produce Fig3-6(a-f), Fig7(a-d), and Movies 1..4
%% Desired Mapping:
% CASE 1 (wave from water, IC centered at -L/2):
%   h=50  -> Fig3 (a-f), Fig7a, Movie1
%   h=150 -> Fig4 (a-f), Fig7b, Movie2
%
% CASE 2 (wave from ice, IC centered at +L/2):
%   h=50  -> Fig5 (a-f), Fig7c, Movie3
%   h=150 -> Fig6 (a-f), Fig7d, Movie4
%% =======================
h_value = [50, 150];

figBase_case1_list   = [3, 4];   % Case 1: by h
figBase_case2_list   = [5, 6];   % Case 2: by h
movieNums_case1_list = [1, 2];   % Case 1 movies
movieNums_case2_list = [3, 4];   % Case 2 movies
fig7_case1_letters   = ['a','b'];
fig7_case2_letters   = ['c','d'];

for idx = 1:length(h_value)
    h = h_value(idx);

    H_2 = H_1 - ((p_i/p_w)*h);
    D   = (E * h^3) / (12 * (1 - v^2));

    Eigenvalues = compute_eigenvalues_values_F2(H_1,H_2, h, L, E, omega);
    NM = length(Eigenvalues);
    Eigenvalues = Eigenvalues(1:NM);

    [phi, w, w2, w3, w4] = All_fun_F2(Eigenvalues, H_1, H_2, h, E, L, x, NM);

    % Static mode
    [phi_0,w_0,w2_0,w3_0,w4_0] = Static_Mode(L,x,p_w,g,D);
    phi(:,1)=phi_0; w(:,1)=w_0; w2(:,1)=w2_0; w3(:,1)=w3_0; w4(:,1)=w4_0;

    % Orthonormal scaling
    for k = 1:NM
        Inner_product = sum(p_w .* g .* w(:,k) .* conj(w(:,k)) * delta_x) ...
                      + sum(D .* w(x >= 0,k) .* conj(w4(x >= 0,k)) * delta_x);
        scale = 1/sqrt(Inner_product);
        w(:,k)  = w(:,k)  * scale;
        w2(:,k) = w2(:,k) * scale;
        w3(:,k) = w3(:,k) * scale;
        w4(:,k) = w4(:,k) * scale;
    end

    %% ==========================================================
    % CASE 1: Wave comes from Water (IC centered at -L/2)
    %% ==========================================================
    f_x = exp(-1e-6*(x + L/2).^2).';
    g_x = zeros(length(x),1);

    C_n = zeros(NM,1);
    D_n = zeros(NM,1);
    for j=1:NM
        C_n(j)=sum(p_w*g*f_x.*conj(w(:,j))*delta_x)+ ...
               sum(D*f_x(x >= 0).*conj(w4(x >= 0,j))*delta_x);
        D_n(j)=sum(p_w*g*g_x.*conj(w(:,j))*delta_x)+ ...
               sum(D*g_x(x >= 0).*conj(w4(x >= 0,j))*delta_x);
    end

    % Figure base for CASE 1 snapshots (h=50 -> Fig3, h=150 -> Fig4)
    figBase_case1 = figBase_case1_list(idx);

    % Snapshots -> Fig3/4 (a-f)
    for jj = 1:length(t_figs)
        t_current = t_figs(jj);
        W_x_t  = w*(diag(cos(Eigenvalues*t_current))*C_n + ...
                   diag(sin(Eigenvalues*t_current)./Eigenvalues)*D_n);

        f = figure('Visible','on');
        plot(x(x < 0)/L, real(W_x_t(x < 0)), 'LineWidth', 2);
        hold on;
        plot(x(x >= 0)/L, real(W_x_t(x >= 0)), 'LineWidth', 5);
        plot(x/L, f_x, 'k:');
        hold off;

        ylim([-1.2, 1.2]);
        xlabel('$$x/L\;$$', 'FontSize', 20, 'Interpreter', 'latex');
        ylabel('$$W(x,t)\;$$', 'FontSize', 20, 'Interpreter', 'latex');
        legend({'Free surface displacement','Ice shelf displacement','$f(x)$ initial condition'}, ...
            'Interpreter', 'latex', 'FontSize', 15, 'Location', 'best');
        set(gca, 'FontSize', 20);

        out_eps = fullfile(figures_dir, sprintf('fig%d%c.eps', figBase_case1, letters(jj)));
        set(f,'Renderer','painters');
        print(f, out_eps, '-depsc2');
        close(f);
    end

    % Movie number for CASE 1 (h=50 -> Movie1, h=150 -> Movie2)
    movieNum_case1 = movieNums_case1_list(idx);

    frames(length(t_movie)) = struct('cdata', [], 'colormap', []);
    fig_mov = figure('Visible','on');  % keep visible for getframe reliability
    for ii = 1:length(t_movie)
        t_current = t_movie(ii);
        W_x_t  = w*(diag(cos(Eigenvalues*t_current))*C_n + ...
                   diag(sin(Eigenvalues*t_current)./Eigenvalues)*D_n);

        clf(fig_mov);
        plot(x(x < 0)/L, real(W_x_t(x < 0)), 'LineWidth', 2);
        hold on;
        plot(x(x >= 0)/L, real(W_x_t(x >= 0)), 'LineWidth', 5);
        plot(x/L, f_x, 'k:');
        hold off;

        ylim([-1.2, 1.2]);
        xlabel('$$x/L\;$$', 'FontSize', 20, 'Interpreter', 'latex');
        ylabel('$$W(x,t)\;$$', 'FontSize', 20, 'Interpreter', 'latex');
        legend({'Free surface displacement','Ice shelf displacement','$f(x)$ initial condition'}, ...
            'Interpreter', 'latex', 'FontSize', 15, 'Location', 'best');
        set(gca, 'FontSize', 20);

        drawnow;
        frames(ii) = getframe(fig_mov);
    end
    close(fig_mov);

    vw = VideoWriter(fullfile(movies_dir, sprintf('Movie%d.mp4', movieNum_case1)), 'MPEG-4');
    vw.FrameRate = 10;
    open(vw); writeVideo(vw, frames); close(vw);

    % Error Analysis for CASE 1 -> Fig7a (h=50) or Fig7b (h=150)
    Rel_Error = zeros(NM,1);
    f_2x = (exp(-1e-6*(x + L/2).^2) .* (4e-12*(x + L/2).^2 - 2e-6)).';
    for count = 1:NM
        f_N    = w(:,1:count)  * C_n(1:count);
        fN_2x  = w2(:,1:count) * C_n(1:count);

        diff_f  = f_x  - f_N;
        diff_2x = f_2x - fN_2x;

        norm_f_sq   = (p_w*g) * sum(abs(f_x).^2) * delta_x ...
                    + D * sum(abs(f_2x(x >= 0)).^2) * delta_x;

        norm_err_sq = (p_w*g) * sum(abs(diff_f).^2) * delta_x ...
                    + D * sum(abs(diff_2x(x >= 0)).^2) * delta_x;

        Rel_Error(count) = sqrt(norm_err_sq) / sqrt(norm_f_sq);
    end

    fE = figure('Visible','on');
    plot(1:NM, Rel_Error, 'o', 'LineStyle','none','MarkerSize', 6, ...
        'MarkerFaceColor', [0 0.4470 0.7410], 'MarkerEdgeColor', 'k');
    xlabel('$N_{modes}$', 'FontSize', 22, 'Interpreter', 'latex');
    ylabel('Relative error', 'FontSize', 22, 'Interpreter', 'latex');
    ylim([0, 1]);
    set(gca, 'FontSize', 20);

    fig7_letter_case1 = fig7_case1_letters(idx); % a or b
    out_eps = fullfile(figures_dir, sprintf('fig7%c.eps', fig7_letter_case1));
    set(fE,'Renderer','painters');
    print(fE, out_eps, '-depsc2');
    close(fE);

    %% ==========================================================
    % CASE 2: Wave comes from Ice (IC centered at +L/2)
    %% ==========================================================
    f_x = exp(-1e-6*(x - L/2).^2).';
    g_x = zeros(length(x),1);

    C_n = zeros(NM,1);
    D_n = zeros(NM,1);
    for j=1:NM
        C_n(j)=sum(p_w*g*f_x.*conj(w(:,j))*delta_x)+ ...
               sum(D*f_x(x >= 0).*conj(w4(x >= 0,j))*delta_x);
        D_n(j)=sum(p_w*g*g_x.*conj(w(:,j))*delta_x)+ ...
               sum(D*g_x(x >= 0).*conj(w4(x >= 0,j))*delta_x);
    end

    % Figure base for CASE 2 snapshots (h=50 -> Fig5, h=150 -> Fig6)
    figBase_case2 = figBase_case2_list(idx);

    % Snapshots -> Fig5/6 (a-f)
    for jj = 1:length(t_figs)
        t_current = t_figs(jj);
        W_x_t  = w*(diag(cos(Eigenvalues*t_current))*C_n + ...
                   diag(sin(Eigenvalues*t_current)./Eigenvalues)*D_n);

        f = figure('Visible','on');
        plot(x(x < 0)/L, real(W_x_t(x < 0)), 'LineWidth', 2);
        hold on;
        plot(x(x >= 0)/L, real(W_x_t(x >= 0)), 'LineWidth', 5);
        plot(x/L, f_x, 'k:');
        hold off;

        ylim([-1.2, 1.2]);
        xlabel('$$x/L\;$$', 'FontSize', 20, 'Interpreter', 'latex');
        ylabel('$$W(x,t)\;$$', 'FontSize', 20, 'Interpreter', 'latex');
        legend({'Free surface displacement','Ice shelf displacement','$f(x)$ initial condition'}, ...
            'Interpreter', 'latex', 'FontSize', 15, 'Location', 'best');
        set(gca, 'FontSize', 20);

        out_eps = fullfile(figures_dir, sprintf('fig%d%c.eps', figBase_case2, letters(jj)));
        set(f,'Renderer','painters');
        print(f, out_eps, '-depsc2');
        close(f);
    end

    % Movie number for CASE 2 (h=50 -> Movie3, h=150 -> Movie4)
    movieNum_case2 = movieNums_case2_list(idx);

    frames(length(t_movie)) = struct('cdata', [], 'colormap', []);
    fig_mov = figure('Visible','on');  % keep visible for getframe reliability
    for ii = 1:length(t_movie)
        t_current = t_movie(ii);
        W_x_t  = w*(diag(cos(Eigenvalues*t_current))*C_n + ...
                   diag(sin(Eigenvalues*t_current)./Eigenvalues)*D_n);

        clf(fig_mov);
        plot(x(x < 0)/L, real(W_x_t(x < 0)), 'LineWidth', 2);
        hold on;
        plot(x(x >= 0)/L, real(W_x_t(x >= 0)), 'LineWidth', 5);
        plot(x/L, f_x, 'k:');
        hold off;

        ylim([-1.2, 1.2]);
        xlabel('$$x/L\;$$', 'FontSize', 20, 'Interpreter', 'latex');
        ylabel('$$W(x,t)\;$$', 'FontSize', 20, 'Interpreter', 'latex');
        legend({'Free surface displacement','Ice shelf displacement','$f(x)$ initial condition'}, ...
            'Interpreter', 'latex', 'FontSize', 15, 'Location', 'best');
        set(gca, 'FontSize', 20);

        drawnow;
        frames(ii) = getframe(fig_mov);
    end
    close(fig_mov);

    vw = VideoWriter(fullfile(movies_dir, sprintf('Movie%d.mp4', movieNum_case2)), 'MPEG-4');
    vw.FrameRate = 10;
    open(vw); writeVideo(vw, frames); close(vw);

    % Error Analysis for CASE 2 -> Fig7c (h=50) or Fig7d (h=150)
    Rel_Error = zeros(NM,1);
    f_2x = (exp(-1e-6*(x - L/2).^2) .* (4e-12*(x - L/2).^2 - 2e-6)).';
    for count = 1:NM
        f_N    = w(:,1:count)  * C_n(1:count);
        fN_2x  = w2(:,1:count) * C_n(1:count);

        diff_f  = f_x  - f_N;
        diff_2x = f_2x - fN_2x;

        norm_f_sq   = (p_w*g) * sum(abs(f_x).^2) * delta_x ...
                    + D * sum(abs(f_2x(x >= 0)).^2) * delta_x;

        norm_err_sq = (p_w*g) * sum(abs(diff_f).^2) * delta_x ...
                    + D * sum(abs(diff_2x(x >= 0)).^2) * delta_x;

        Rel_Error(count) = sqrt(norm_err_sq) / sqrt(norm_f_sq);
    end

    fE = figure('Visible','on');
    plot(1:NM, Rel_Error, 'o', 'LineStyle','none','MarkerSize', 6, ...
        'MarkerFaceColor', [0 0.4470 0.7410], 'MarkerEdgeColor', 'k');
    xlabel('$N_{modes}$', 'FontSize', 22, 'Interpreter', 'latex');
    ylabel('Relative error', 'FontSize', 22, 'Interpreter', 'latex');
    ylim([0, 1]);
    set(gca, 'FontSize', 20);

    fig7_letter_case2 = fig7_case2_letters(idx); % c or d
    out_eps = fullfile(figures_dir, sprintf('fig7%c.eps', fig7_letter_case2));
    set(fE,'Renderer','painters');
    print(fE, out_eps, '-depsc2');
    close(fE);
end

% Graphical_Abstract
for t_current = 0
    W_x_t  = w*(diag(cos(Eigenvalues*t_current))*C_n + diag(sin(Eigenvalues*t_current)./Eigenvalues)*D_n);
    fig = figure('Units', 'inches', ...
                 'Position', [0 0 6 5], ...
                 'Color', 'k');
    set(fig, 'PaperUnits', 'inches');
    set(fig, 'PaperPosition', [0 0 2.36 1.97]);
    set(fig, 'PaperSize', [2.36 1.97]);
    plot(x(x < 0)/L, real(W_x_t(x < 0)), 'Color', [0.7 0.85 1], 'LineWidth', 2);  
    hold on;
    plot(x(x >= 0)/L, real(W_x_t(x >= 0)), 'Color', 'w', 'LineWidth', 5);  
    hold off;
    axis off; 
    set(gcf, 'InvertHardcopy', 'off');
    print(fullfile(figures_dir,'Graphical_Abstract'), '-djpeg', '-r300');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



%% Functions
%% compute_eigenvalues_values
function Eigenvalues = compute_eigenvalues_values_F2(H_1,H_2, h, L, E, omega)
omega_values_candidates= zeros(size(omega));
det_M=zeros(size(omega));

% Loop over omega to compute det(M)
for i = 1:length(omega)
M=compute_matrix_M_F2(omega(i), H_1, h, H_2, E,L);
det_M(i) = det(M);
end
%%% Find candidates for Zeros of the determinant
for i = 1:length(omega)-1
    if (real(det_M(i)) >= 0 && real(det_M(i+1)) <= 0) || (real(det_M(i)) <= 0 && real(det_M(i+1)) >= 0)
        omega_values_candidates(i) = (omega(i) + omega(i+1)) / 2;
    elseif (imag(det_M(i)) >= 0 && imag(det_M(i+1)) <= 0) || (imag(det_M(i)) <= 0 && imag(det_M(i+1)) >= 0)
        omega_values_candidates(i) = (omega(i) + omega(i+1)) / 2;
    end
end
omega_values_candidates = nonzeros(omega_values_candidates);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Apply the iterative method from the paper to refine omega_values
tol=1e-10;
h_step=1e-10;
omega_values = 0*omega_values_candidates;
for i = 1:length(omega_values_candidates)
    w_0 = omega_values_candidates(i);
    accuracy=1;
    while abs(accuracy) > tol 
        % Compute M(w_0) and M'(w_0) using finite difference
        M_w0 = compute_matrix_M_F2(w_0, H_1, h, H_2, E, L);
        M_w0_plus_h = compute_matrix_M_F2(w_0 + h_step, H_1, h, H_2, E, L);
        M_w0_minus_h = compute_matrix_M_F2(w_0 - h_step, H_1, h, H_2, E, L);
        M_prime_w0 = (M_w0_plus_h - M_w0_minus_h) / (2 * h_step);
        %Solve the generalized eigenvalue problem M(w_0)v = λM'(w_0)v
        %M_prime_w0 =  M_prime_function(w_0, H_1, h, H_2, E,L);
        [~, D] = eig(M_w0, M_prime_w0);
        [~, I] = min(abs(diag(D)));
        lambda = D(I, I);
        [~, D] = eig(M_w0);
        [~, I] = min(abs(diag(D)));
        accuracy = D(I,I); % eigenvalue that should be zero
        % Update w_0
        w_0 = w_0 - real(lambda);
    end
    omega_values(i) = w_0;
end
Eigenvalues = uniquetol(omega_values, 5e-3);
end
%% compute_matrix_M
function M = compute_matrix_M_F2(omega, H_1, h, H_2, E, L)
    k = Kroots_F2(omega, H_1); 
    r = Rroots_F2(omega, h, H_2, E);
    M = [1i*k*exp(-1i*k*L), -1i*k*exp(1i*k*L), 0, 0, 0, 0, 0, 0;
         1, 1, -1, -1, -1, -exp(r(1)*L), -exp(r(2)*L), -exp(r(3)*L);
         H_1*1i*k, -H_1*1i*k, -r(1)*H_2, -r(2)*H_2, -r(3)*H_2, r(1)*exp(r(1)*L)*H_2, r(2)*exp(r(2)*L)*H_2, r(3)*exp(r(3)*L)*H_2;
         0, 0, r(1)^4, r(2)^4, r(3)^4, r(1)^4*exp(r(1)*L), r(2)^4*exp(r(2)*L), r(3)^4*exp(r(3)*L);
         0, 0, r(1)^5, r(2)^5, r(3)^5, -r(1)^5*exp(r(1)*L), -r(2)^5*exp(r(2)*L), -r(3)^5*exp(r(3)*L);
         0, 0, r(1)*exp(r(1)*L), r(2)*exp(r(2)*L), r(3)*exp(r(3)*L), -r(1), -r(2), -r(3);
         0, 0, r(1)^2*exp(r(1)*L), r(2)^2*exp(r(2)*L), r(3)^2*exp(r(3)*L), r(1)^2, r(2)^2, r(3)^2;
         0, 0, r(1)^3*exp(r(1)*L), r(2)^3*exp(r(2)*L), r(3)^3*exp(r(3)*L), -r(1)^3, -r(2)^3, -r(3)^3];
    M = diag([1; 1; 1/H_1/k; r(1)^(-4); r(1)^(-5); r(1)^(-1); r(1)^(-2); r(1)^(-3)])*M;
end
%% Roots
function r_roots = Rroots_F2(omega, h, H_2,E)
% Constants and parameters
v = 0.33; % Poisson's ratio
g = 9.81; % Acceleration due to gravity (m/s^2)
p_w = 1025; % Density of water (kg/m^3)
p_i = 922.5; % Density of ice (kg/m^3)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Find r roots
FR=(E * h^3) / 12 / (1 - v^2);
A= (H_2*FR)/p_w;
B= (H_2 * g) - ((H_2 * omega.^2 * p_i * h)/ p_w);
C1= omega.^2;
p = [A, 0, 0, 0, B, 0, C1];
r = roots(p);
pr=10;
% Select specific roots based on the conditions
for count = 1:length(r)
    if real(round(r(count), pr)) == 0 && imag(round(r(count), pr)) > 0
        r(3) = r(count);
    elseif real(round(r(count), pr)) < 0 && imag(round(r(count), pr)) > 0
        r(1) = r(count);
    elseif real(round(r(count), pr)) < 0 && imag(round(r(count), pr)) < 0
        r(2) = r(count);
    end
end

% Delete the rest of the roots
r_roots=[r(1);r(2);r(3)];
end
function k_roots = Kroots_F2(omega,H_1)
% Constants and parameters
g = 9.81; % Acceleration due to gravity (m/s^2)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Find k roots
R = (omega^2) / g /H_1;
q = [1, 0, R];
k = roots(q);
k_roots= abs(k(1));
end
%% Moodes
function [phi, w, w2, w3, w4] = All_fun_F2(Eigenvalues, H_1, H_2, h, E, L,x,NM)
phi=zeros(length(x),NM);
w=zeros(length(x),NM);
w2=zeros(length(x),NM);
w3=zeros(length(x),NM);
w4=zeros(length(x),NM);

% Loop to find the mode of potenatial velocity phi(x)
for j=1:NM
M = compute_matrix_M_F2(Eigenvalues(j), H_1, h, H_2, E, L);
V = null(M);
R=V(1:2);
alpha=V(3:5);
beta=V(6:8);
k = Kroots_F2(Eigenvalues(j), H_1);
r = Rroots_F2(Eigenvalues(j), h, H_2, E);
    for i=1:length(x)
        if x(i)<=0
            phi(i,j)= R(1)*exp(1i*k*x(i)) +...
                R(2) * exp(-1i*k*x(i));
        
            w(i,j) = (H_1/(-1i)/Eigenvalues(j))*(-k^2 * (R(1) * exp(1i*k*x(i)) + R(2) * exp(-1i*k*x(i))));

        elseif (0 <= x(i) && x(i) <= L)
           phi(i,j)= beta(1)*exp(-r(1)*(x(i)-L))+...
                beta(2)*exp(-r(2)*(x(i)-L))+...
                beta(3)*exp(-r(3)*(x(i)-L))+...
                alpha(1)*exp(r(1)*(x(i)))+...
                alpha(2)*exp(r(2)*(x(i)))+...
                alpha(3)*exp(r(3)*(x(i)));

      
            w(i,j) = (H_2/(-1i)/Eigenvalues(j))*(r(1)^2 * (beta(1) * exp(-r(1)*(x(i)-L)) + alpha(1) * exp(r(1)*(x(i)))) + ...
                r(2)^2 * (beta(2) * exp(-r(2)*(x(i)-L)) + alpha(2) * exp(r(2)*(x(i)))) + ...
                r(3)^2 * (beta(3) * exp(-r(3)*(x(i)-L)) + alpha(3) * exp(r(3)*(x(i)))));

            w2(i,j) = (H_2/(-1i)/Eigenvalues(j))*(r(1)^4 * (beta(1) * exp(-r(1)*(x(i)-L)) + alpha(1) * exp(r(1)*(x(i)))) + ...
                          r(2)^4 * (beta(2) * exp(-r(2)*(x(i)-L)) + alpha(2) * exp(r(2)*(x(i)))) + ...
                          r(3)^4 * (beta(3) * exp(-r(3)*(x(i)-L)) + alpha(3) * exp(r(3)*(x(i)))));

            w3(i,j) =  (H_2/(-1i)/Eigenvalues(j))*(r(1)^5 * (-beta(1) * exp(-r(1)*(x(i)-L)) + alpha(1) * exp(r(1)*(x(i)))) + ...
                          r(2)^5 * (-beta(2) * exp(-r(2)*(x(i)-L)) + alpha(2) * exp(r(2)*(x(i)))) + ...
                          r(3)^5 * (-beta(3) * exp(-r(3)*(x(i)-L)) + alpha(3) * exp(r(3)*(x(i)))));

            w4(i,j) = (H_2/(-1i)/Eigenvalues(j))*(r(1)^6 * (beta(1) * exp(-r(1)*(x(i)-L)) + alpha(1) * exp(r(1)*(x(i)))) + ...
                          r(2)^6 * (beta(2) * exp(-r(2)*(x(i)-L)) + alpha(2) * exp(r(2)*(x(i)))) + ...
                          r(3)^6 * (beta(3) * exp(-r(3)*(x(i)-L)) + alpha(3) * exp(r(3)*(x(i)))));
        end
    end
  w(:, j) = w(:, j) * -1i * Eigenvalues(j) / k^2 / H_1;
  w2(:, j) = w2(:, j) * -1i * Eigenvalues(j) / k^2 / H_1;
  w3(:, j) = w3(:, j) * -1i * Eigenvalues(j) / k^2 / H_1;
  w4(:, j) = w4(:, j) * -1i * Eigenvalues(j) / k^2 / H_1;
end
end
%% Static Mode
%% The Static Mode
function [phi_0,w_0,w2_0,w3_0,w4_0] = Static_Mode(L,x,p_w,g,D)
s= exp(1i*pi/4)*(p_w*g/D)^(1/4);

M = [1, 0, 1, exp(-s*L(end));
0, 1, 1, -exp(-s*L(end));
-cos(s*L(end)), sin(s*L(end)), exp(-s*L(end)), 1;
-sin(s*L(end)), -cos(s*L(end)), exp(-s*L(end)), -1];

f = [-1; 0; 0; 0];
C = M\f;
phi_omega_0= ones(size(x));
w_omega_0= ones(size(x));
d2w_omega_0= ones(size(x));
d3w_omega_0= ones(size(x));
d4w_omega_0= ones(size(x));
for ii=1:length(x)
if x(ii)>0
phi_omega_0 (ii) = x(ii) ...
  + (C(1)/s)*sin(s*(x(ii) - L(end))) ...
  - (C(2)/s)*cos(s*(x(ii) - L(end))) ...
  + (C(3)/s)*exp(s*(x(ii) - L(end))) ...
  - (C(4)/s)*exp(-s*x(ii));

w_omega_0 (ii) = 1+C(1)*cos(s*(x(ii)-L(end)))+C(2)*sin(s*(x(ii)-L(end)))...
+C(3)*exp(s*(x(ii)-L(end)))+C(4)*exp(-s*x(ii));

d2w_omega_0 (ii) = ...
    - C(1)*s^2*cos(s*(x(ii) - L(end))) ...
    - C(2)*s^2*sin(s*(x(ii) - L(end))) ...
    + C(3)*s^2*exp(s*(x(ii) - L(end))) ...
    + C(4)*s^2*exp(-s*x(ii));

d3w_omega_0 (ii) = ...
    + C(1)*s^3 * sin(s*(x(ii) - L(end))) ...
    - C(2)*s^3 * cos(s*(x(ii) - L(end))) ...
    + C(3)*s^3 * exp(s*(x(ii) - L(end))) ...
    - C(4)*s^3 * exp(-s*x(ii));

d4w_omega_0 (ii) = ...
    + C(1)*s^4 * cos(s*(x(ii) - L(end))) ...
    + C(2)*s^4 * sin(s*(x(ii) - L(end))) ...
    + C(3)*s^4 * exp(s*(x(ii) - L(end))) ...
    + C(4)*s^4 * exp(-s*x(ii));
end
end
phi_0(:,1)= phi_omega_0;
w_0(:,1)= w_omega_0;
w2_0(:,1)=d2w_omega_0;
w3_0(:,1)=d3w_omega_0;
w4_0(:,1)=d4w_omega_0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end