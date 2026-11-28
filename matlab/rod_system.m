clear; clc; close all;

N_ind = 2018;
g_ind = mod(2025, 10);
K_ind = 10 * N_ind + g_ind;

r7  = mod(K_ind, 7);
r9  = mod(K_ind, 9);
r11 = mod(K_ind, 11);
r13 = mod(K_ind, 13);
r17 = mod(K_ind, 17);
r19 = mod(K_ind, 19);

a  = 1.0 + 0.1 * r9;
b  = 0.8 + 0.1 * r11;
h  = 1.0 + 0.2 * r7;
Fx = (2 + 0.5 * r13) * 1e3;
Fy = (1 + 0.5 * r17) * 1e3;
Fz = (10 + r19) * 1e3;
A  = (300 + 50 * r7) * 1e-6;
E  = 210e9;

cvorovi = [
    0,   0,   0;
    a,   0,   0;
    a,   b,   0;
    0,   b,   0;
    a/2, b/2, h
];

stapovi = [
    1, 5;
    2, 5;
    3, 5;
    4, 5
];

broj_cvorova = size(cvorovi, 1);
broj_stapova = size(stapovi, 1);
broj_dof = 3 * broj_cvorova;

K_glob = zeros(broj_dof, broj_dof);
L_vec = zeros(broj_stapova, 1);
dr_mat = zeros(broj_stapova, 3);
n_mat = zeros(broj_stapova, 3);

for e = 1:broj_stapova
    i = stapovi(e, 1);
    j = stapovi(e, 2);
    dr = cvorovi(j, :) - cvorovi(i, :);
    Le = norm(dr);
    ne = (dr / Le)';
    dr_mat(e, :) = dr;
    L_vec(e) = Le;
    n_mat(e, :) = ne';
    
    k3 = (E * A / Le) * (ne * ne');
    ke = [k3, -k3; -k3, k3];
    
    dof = [3*i-2, 3*i-1, 3*i, 3*j-2, 3*j-1, 3*j];
    K_glob(dof, dof) = K_glob(dof, dof) + ke;
end

F_glob = zeros(broj_dof, 1);
F_glob(13:15) = [Fx; Fy; -Fz];

oslonjeni_dof = 1:12;
slobodni_dof = setdiff(1:broj_dof, oslonjeni_dof);

U = zeros(broj_dof, 1);
U(slobodni_dof) = K_glob(slobodni_dof, slobodni_dof) \ F_glob(slobodni_dof);

R_glob = K_glob * U - F_glob;

N_sile = zeros(broj_stapova, 1);
sigma = zeros(broj_stapova, 1);
N_od_Fx = zeros(broj_stapova, 1);
N_od_Fy = zeros(broj_stapova, 1);
N_od_Fz = zeros(broj_stapova, 1);

for e = 1:broj_stapova
    i = stapovi(e, 1);
    j = stapovi(e, 2);
    ui = U(3*i-2 : 3*i);
    uj = U(3*j-2 : 3*j);
    ne = n_mat(e, :)';
    k_aks = E * A / L_vec(e);
    N_od_Fx(e) = k_aks * ne(1) * (uj(1) - ui(1));
    N_od_Fy(e) = k_aks * ne(2) * (uj(2) - ui(2));
    N_od_Fz(e) = k_aks * ne(3) * (uj(3) - ui(3));
    N_sile(e) = N_od_Fx(e) + N_od_Fy(e) + N_od_Fz(e);
    sigma(e) = N_sile(e) / A;
end

fmt = @(val, dec) strrep(sprintf(['%.' num2str(dec) 'f'], val), '.', ',');

fprintf('Duzina svakog stapa: Le = %s m\n', fmt(L_vec(1), 5));
fprintf('Pomeranja vrha (cvor 5): u5 = %s mm | v5 = %s mm | w5 = %s mm\n\n', ...
    fmt(U(13)*1e3, 4), fmt(U(14)*1e3, 4), fmt(U(15)*1e3, 4));

Oslonac_ozn = {'(0, 0, 0)'; '(a, 0, 0)'; '(a, b, 0)'; '(0, b, 0)'};
dx_col = arrayfun(@(x) fmt(x, 2), dr_mat(:, 1), 'UniformOutput', false);
dy_col = arrayfun(@(x) fmt(x, 2), dr_mat(:, 2), 'UniformOutput', false);
dz_col = arrayfun(@(x) fmt(x, 2), dr_mat(:, 3), 'UniformOutput', false);
nx_col = arrayfun(@(x) fmt(x, 5), n_mat(:, 1), 'UniformOutput', false);
ny_col = arrayfun(@(x) fmt(x, 5), n_mat(:, 2), 'UniformOutput', false);
nz_col = arrayfun(@(x) fmt(x, 5), n_mat(:, 3), 'UniformOutput', false);

Tabela_1 = table((1:4)', Oslonac_ozn, dx_col, dy_col, dz_col, nx_col, ny_col, nz_col, ...
    'VariableNames', {'Stap', 'Oslonac', 'dx_m', 'dy_m', 'dz_m', 'nx', 'ny', 'nz'});

fprintf('TABELA 1: Projekcije i kosinusi pravca\n');
disp(Tabela_1)

od_Fx_col = arrayfun(@(x) fmt(x/1e3, 4), N_od_Fx, 'UniformOutput', false);
od_Fy_col = arrayfun(@(x) fmt(x/1e3, 4), N_od_Fy, 'UniformOutput', false);
od_Fz_col = arrayfun(@(x) fmt(x/1e3, 4), N_od_Fz, 'UniformOutput', false);
N_kN_col  = arrayfun(@(x) fmt(x/1e3, 4), N_sile,  'UniformOutput', false);
sig_col   = arrayfun(@(x) fmt(x/1e6, 3), sigma,   'UniformOutput', false);

Tabela_2 = table((1:4)', od_Fx_col, od_Fy_col, od_Fz_col, N_kN_col, sig_col, ...
    'VariableNames', {'Stap', 'od_Fx_kN', 'od_Fy_kN', 'od_Fz_kN', 'N_kN', 'sigma_MPa'});

fprintf('TABELA 2: Sile i naponi u stapovima\n');
disp(Tabela_2)

Rx_vec = R_glob(1:3:10) / 1e3;
Ry_vec = R_glob(2:3:11) / 1e3;
Rz_vec = R_glob(3:3:12) / 1e3;

Oslonac_red = {'1'; '2'; '3'; '4'; 'Zbir reakcija'; 'Spoljasnja sila'};
Rx_vals = [Rx_vec; sum(Rx_vec); Fx/1e3];
Ry_vals = [Ry_vec; sum(Ry_vec); Fy/1e3];
Rz_vals = [Rz_vec; sum(Rz_vec); -Fz/1e3];

Rx_col = arrayfun(@(x) fmt(x, 4), Rx_vals, 'UniformOutput', false);
Ry_col = arrayfun(@(x) fmt(x, 4), Ry_vals, 'UniformOutput', false);
Rz_col = arrayfun(@(x) fmt(x, 4), Rz_vals, 'UniformOutput', false);

Tabela_3 = table(Oslonac_red, Rx_col, Ry_col, Rz_col, ...
    'VariableNames', {'Oslonac', 'Rx_kN', 'Ry_kN', 'Rz_kN'});

fprintf('TABELA 3: Reakcije u osloncima i provera ravnoteze\n');
disp(Tabela_3)

N_kN = N_sile / 1e3;
col_green = [0.27, 0.58, 0.42];
col_red   = [0.78, 0.35, 0.35];

figure(1);
hold on;
for e = 1:broj_stapova
    if N_kN(e) >= 0
        bar(e, N_kN(e), 0.35, 'FaceColor', col_green, 'EdgeColor', [0.1, 0.4, 0.2], 'LineWidth', 1.1);
        text(e, N_kN(e) + 0.6, fmt(N_kN(e), 2), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 10);
    else
        bar(e, N_kN(e), 0.35, 'FaceColor', col_red, 'EdgeColor', [0.55, 0.15, 0.15], 'LineWidth', 1.1);
        text(e, N_kN(e) - 0.6, fmt(N_kN(e), 2), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 10);
    end
end
yline(0, 'k-', 'LineWidth', 1);
box on;
xlim([0.4, 4.6]);
ylim([min(N_kN) - 2.5, max(N_kN) + 2.5]);
xticks(1:4);
xticklabels({'\v{s}tap 1', '\v{s}tap 2', '\v{s}tap 3', '\v{s}tap 4'});
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 11);
ylabel('$N\ [\mathrm{kN}]$', 'Interpreter', 'latex', 'FontSize', 12);