clc; clear; close all;

%% ================= Domain =================
L = 20;
Nx = 1600;
dx = L/(Nx-1);
x = linspace(0,L,Nx);

T  = 80;
dt = 0.0005;
Nt = round(T/dt);
time_vec = (1:Nt)*dt;

%% ================= Parameters =================
mu = 1;
K  = 1;
p_ini = 0.5;

Dm = 0.02;
lambda = 0;

threshold = 0.1;
e_ini = 0.5;

%% ================= alpha-beta grid =================
alpha_list = [5 10 15 20];
beta_list  = [5 10 15 20];

Na = length(alpha_list);
Nb = length(beta_list);

speed_mat      = nan(Na, Nb);
analytical_mat = nan(Na, Nb);

%% ================= LOOP =================
for i = 1:Na
    for j = 1:Nb

        a_val = alpha_list(i);
        b_val = beta_list(j);

        alpha = @(e) a_val*e;
        beta  = @(e) b_val*(1-e);

        %% ===== Initial condition =====
        p = zeros(1,Nx); p(x<=2) = p_ini;
        m = zeros(1,Nx);
        e = e_ini * ones(1,Nx);

        front_pos = nan(1,Nt);

        %% ===== Time loop =====
        for step = 1:Nt

            n = p + m;

            %% ===== NONLINEAR DIFFUSION =====
            D_e = Dm*(1 - e/K);
            flux = zeros(1,Nx);

            for ii = 2:Nx-1
                D_ip = 0.5*(D_e(ii) + D_e(ii+1));
                D_im = 0.5*(D_e(ii) + D_e(ii-1));

                flux(ii) = ( D_ip*(m(ii+1)-m(ii)) ...
                           - D_im*(m(ii)-m(ii-1)) ) / dx^2;
            end

            % Neumann BC
            flux(1)  = (D_e(2)*(m(2)-m(1)))/dx^2;
            flux(Nx) = (D_e(Nx-1)*(m(Nx-1)-m(Nx)))/dx^2;

            %% ===== Switching =====
            ap = alpha(e).*p;
            bm = beta(e).*m;

            %% ===== Update =====
            p = max(p + dt*( mu*p.*(1-(n+e)/K) - ap + bm ),0);
            m = max(m + dt*( flux + ap - bm ),0);
            e = max(e + dt*( -lambda*m.*e ),0);

            %% ===== FRONT =====
            n_total = p + m;
            idx = find(n_total >= threshold, 1, 'last');

            if ~isempty(idx)
                if idx < Nx
                    x1 = x(idx); x2 = x(idx+1);
                    y1 = n_total(idx); y2 = n_total(idx+1);
                    front_pos(step) = x1 + (threshold - y1)*(x2 - x1)/(y2 - y1);
                else
                    front_pos(step) = x(idx);
                end
            end

        end

        %% ===== SPEED =====
        front_speed = nan(1,Nt);
        for k = 2:Nt
            if ~isnan(front_pos(k)) && ~isnan(front_pos(k-1))
                front_speed(k) = (front_pos(k) - front_pos(k-1)) / dt;
            end
        end

        %% ===== Extract speed =====
        t_target = 55;
        [~, idx_t] = min(abs(time_vec - t_target));
        speed_mat(i,j) = front_speed(idx_t);

        %% ===== Analytical (effective diffusion) =====
        Theta = a_val/(a_val + b_val);
        % D_eff = Dm*(1 - e_ini/K);

        analytical_mat(i,j) = 2*sqrt(Dm * mu * Theta * (1-Theta))*(1 - e_ini/K);

    end
end

%% ================= TRUNCATE =================
speed_trunc      = floor(speed_mat*10000)/10000;
analytical_trunc = floor(analytical_mat*10000)/10000;

%% ================= PLOTS =================
[BB, AA] = meshgrid(beta_list, alpha_list);


%% ================= PERCENTAGE CHANGE / ERROR =================
percent_change = 100 * abs(speed_mat - analytical_mat) ./ abs(analytical_mat);

%% Optional: avoid Inf or NaN if analytical_mat has zeros
percent_change(isnan(percent_change) | isinf(percent_change)) = 0;

%% ================= TRUNCATE =================
speed_trunc         = floor(speed_mat*10000)/10000;
analytical_trunc    = floor(analytical_mat*10000)/10000;
percent_change_trunc = floor(percent_change*100)/100;   % keep 2 decimal places

% 
% 
% error_abs = abs(speed_mat - analytical_mat);
% error_rel = abs(speed_mat - analytical_mat) ./ (abs(analytical_mat) + 1e-12);
% 
% error_abs_trunc = floor(error_abs*10000)/10000;
% error_rel_trunc = floor(error_rel*10000)/10000;

figure
set(gcf,'Position',[300 285 1361 315])

subplot(1,3,1)
surf(BB, AA, speed_trunc)
xlabel('\beta'); ylabel('\alpha')
title('Numerical (\lambda=0)')
colorbar
view(2); shading interp
set(gca,'FontSize',13)

subplot(1,3,2)
surf(BB, AA, analytical_trunc)
xlabel('\beta'); ylabel('\alpha')
title('Analytical')
colorbar
view(2); shading interp
set(gca,'FontSize',13)

subplot(1,3,3)
surf(BB, AA, percent_change_trunc)
xlabel('\beta'); ylabel('\alpha')
title('Percentage Error (%)')
colorbar
view(2); shading interp
set(gca,'FontSize',13)

% %% ================= ERROR ANALYSIS =================
% error_abs = abs(speed_mat - analytical_mat);
% error_rel = abs(speed_mat - analytical_mat) ./ (abs(analytical_mat) + 1e-12);
% 
% error_abs_trunc = floor(error_abs*10000)/10000;
% error_rel_trunc = floor(error_rel*10000)/10000;
% 
% figure
% set(gcf,'Position',[350 250 900 400])

% subplot(1,2,1)
% surf(BB, AA, error_abs_trunc)
% xlabel('\beta'); ylabel('\alpha')
% title('Absolute Error |c_{num} - c_{ana}|')
% colorbar
% view(2); shading interp
% set(gca,'FontSize',13)

% subplot(1,2,2)
% surf(BB, AA, error_rel_trunc)
% xlabel('\beta'); ylabel('\alpha')
% title('Relative Error')
% colorbar
% view(2); shading interp
% set(gca,'FontSize',13)