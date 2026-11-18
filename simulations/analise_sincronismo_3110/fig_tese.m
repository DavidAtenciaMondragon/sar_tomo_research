% FIG_TESE  Figuras do estudo de sincronismo para a tese (rótulos em português).
%
% Lê apenas os CSV de resultados/ (é preciso ter executado run_all antes) e
% não repete nenhuma simulação (~10 s). Nomenclatura da tese: as estratégias
% E0..E3 do relatório chamam-se M0..M3, porque S0..S3 já designam os solos.
%   tese_sinc_cenario  (a) geometria do voo circular, (b) erro de relógio por
%                      oscilador, (c) fase residual de um modelo de relógio (M1)
%   tese_sinc_resumo   resumo dos experimentos 3 a 6 (equivale a inf_conclusiones)
% As figuras são gravadas em resultados/figs/ e copiadas para doc/figures/.

clear; inicializa;
P = params_sinc();
fc = P.fc;
col = lines(7);
tol_phi = 0.47;                                   % rad, perda de 1 dB (exp1)
cls = {'OCXO', 'TCXO', 'XO', 'XO_BARATO'};
rot = {'OCXO', 'TCXO', 'XO', 'XO barato'};
DIR_TESE = fullfile(RAIZ, '..', '..', 'doc', 'figures', 'sincronismo');
if ~exist(DIR_TESE, 'dir'), mkdir(DIR_TESE); end

% ======================= 1. Cenário e relógio ===========================
tg = P.targets; s = P.escena_semi;
Tv = 2*pi*P.radio/P.v;
th = linspace(0, 2*pi, 361).';
circ = [P.radio*cos(th), P.radio*sin(th), P.alt*ones(size(th))];
t0 = P.rx.t_start;
[tx0, vtx0] = trayectoria(P, 'tx', t0);
rx0 = trayectoria(P, 'rx', t0);
Rd = norm(tx0 - rx0);

f = figure('Position', [50 50 1250 380]);
subplot(1,3,1); hold on; grid on; box on;
plot3(circ(:,1), circ(:,2), circ(:,3), '-', 'Color', [0.5 0.5 0.5]);
plot3(circ(:,1), circ(:,2), 0*circ(:,3), ':', 'Color', [0.7 0.7 0.7]);
plot3([-s s s -s -s], [-s -s s s -s], zeros(1,5), 'k-', 'LineWidth', 0.5);
plot3(tg(:,1), tg(:,2), tg(:,3), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
plot3([tx0(1) rx0(1)], [tx0(2) rx0(2)], [tx0(3) rx0(3)], '--', 'Color', col(2,:), 'LineWidth', 1.2);
plot3([tx0(1) 0 rx0(1)], [tx0(2) 0 rx0(2)], [tx0(3) 0 rx0(3)], '-', 'Color', col(5,:));
plot3(tx0(1), tx0(2), tx0(3), 'o', 'MarkerSize', 8, 'MarkerFaceColor', col(1,:), 'Color', col(1,:));
plot3(rx0(1), rx0(2), rx0(3), 'v', 'MarkerSize', 8, 'MarkerFaceColor', col(2,:), 'Color', col(2,:));
quiver3(tx0(1), tx0(2), tx0(3), 2*vtx0(1), 2*vtx0(2), 0, 0, 'Color', col(1,:), 'LineWidth', 1.5);
text(tx0(1) - 5, tx0(2), tx0(3) - 14, 'Tx/Rx', 'Color', col(1,:), 'HorizontalAlignment', 'right');
text(rx0(1) + 5, rx0(2), rx0(3) + 12, 'Rx passivo', 'Color', col(2,:));
text(mean([tx0(1) rx0(1)]) + 10, mean([tx0(2) rx0(2)]) - 10, P.alt + 4, ...
    sprintf('direto %.1f m', Rd), 'Color', col(2,:), 'FontSize', 8);
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)'); axis equal;
view(-35, 25); xlim([-60 60]); ylim([-60 60]); zlim([0 110]);
title(sprintf('(a) Voo circular comum: R = %g m, h = %g m', P.radio, P.alt));

% Erro de relógio de uma volta e o resíduo que um modelo quadrático (M1) não capta
tr = (0:P.rx.M_slots-1).'*P.PRT0;
V = [ones(size(tr)), tr, tr.^2];
rr = zeros(1, 4);
subplot(1,3,2); hold on; grid on; box on;
for ic = 1:4
    o = osc_clase(cls{ic});
    rs = RandStream('mt19937ar', 'Seed', 40 + ic);   % mesmas sementes de fig_informe
    w = [0; cumsum(o.sigma_y1*sqrt(P.PRT0)*randn(rs, numel(tr)-1, 1))];
    del = 0.6*o.eps_max*tr + 0.25*o.gamma_max*tr.^2 + w;
    rr(ic) = rms(2*pi*fc*(del - V*(V\del)));
    plot(tr, abs(del)*1e6, 'Color', col(ic,:));
end
set(gca, 'YScale', 'log'); xlim([0 tr(end)]);
xlabel('t (s)'); ylabel('|\delta(t) - \delta_0| (\mus)');
legend(rot, 'Location', 'southeast');
title(sprintf('(b) Erro de relógio do receptor (%.0f s)', Tv));

subplot(1,3,3); hold on; grid on; box on;
b = bar(1:4, rr); b.FaceColor = 'flat'; b.CData = col(1:4,:);
yline(tol_phi, 'r:', 'tolerância (1 dB)', 'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment', 'bottom');
set(gca, 'YScale', 'log', 'XTick', 1:4, 'XTickLabel', rot);
for ic = 1:4
    text(ic, rr(ic)*1.6, sprintf('%.2g', rr(ic)), 'HorizontalAlignment', 'center', 'FontSize', 8);
end
ylim([1e-2 1e4]); ylabel('fase residual rms (rad)');
title('(c) Resíduo após o modelo de relógio (M1)');
salva(f, DIR_FIG, DIR_TESE, 'tese_sinc_cenario');

% ======================= 2. Resumo dos experimentos =====================
A3 = readtable(fullfile(DIR_RES, 'exp3_snr.csv'));
B3 = readtable(fullfile(DIR_RES, 'exp3_osc.csv'));
T4 = readtable(fullfile(DIR_RES, 'exp4_patrones.csv'), 'Delimiter', ',');
T4b = readtable(fullfile(DIR_RES, 'exp4_puenteo.csv'));
T5 = readtable(fullfile(DIR_RES, 'exp5_asociacion.csv'));
T6 = readtable(fullfile(DIR_RES, 'exp6_navegacion.csv'));

f = figure('Position', [50 50 1200 700]);
% (a) fase residual frente à SNR do sinal direto
subplot(2,3,1); hold on; box on;
snr = 0:0.5:60;
[ct, cp] = crb_directo(P, snr);
patch([0 60 60 0], [1e-3 1e-3 tol_phi tol_phi], [0.85 0.95 0.85], 'EdgeColor', 'none');
patch([0 17 17 0], [1e-3 1e-3 10 10], [0.92 0.92 0.92], 'EdgeColor', 'none');
h1 = semilogy(snr, 2*pi*fc*ct, '--', 'Color', col(2,:));
h2 = semilogy(snr, cp, '--', 'Color', col(4,:));
s3 = unique(A3.snr);
m2 = arrayfun(@(x) median(A3.ep2(A3.snr == x)), s3);
m3 = arrayfun(@(x) median(A3.ep3(A3.snr == x)), s3);
h3 = semilogy(s3, m2, 'd', 'Color', col(2,:), 'MarkerFaceColor', col(2,:));
h4 = semilogy(s3, m3, 's', 'Color', col(4,:), 'MarkerFaceColor', col(4,:));
set(gca, 'YScale', 'log'); ylim([1e-3 10]); xlim([0 60]); grid on;
text(1, 2.5e-3, 'direto confundido com ecos', 'FontSize', 7, 'Rotation', 90);
text(40, 0.3, 'focaliza (< 1 dB)', 'Color', [0 0.45 0], 'FontSize', 8);
xlabel('SNR do sinal direto por pulso (dB)'); ylabel('\sigma_\phi residual (rad)');
legend([h1 h2 h3 h4], {'M2 teoria 2\pi f_c CRB_\tau', 'M3 teoria CRB_\phi', 'M2 simulado', 'M3 simulado'}, ...
    'Location', 'northeast', 'FontSize', 7);
title('(a) Fase residual \times SNR do direto');

% (b) perda de pico por oscilador
subplot(2,3,2);
med = @(v, c) median(v(strcmp(B3.clase, c)));
Mp = zeros(4,3);
for i = 1:4
    Mp(i,:) = [med(B3.perd2, cls{i}), med(B3.perd3, cls{i}), med(B3.perd4, cls{i})];
end
b = bar(Mp); grid on;
for e = 1:3, b(e).FaceColor = col(e+1,:); end
yline(-1, 'r:');
set(gca, 'XTickLabel', rot);
ylabel('perda de pico frente ao relógio ideal (dB)'); ylim([-32 1]);
legend('M1 modelo', 'M2 retardo', 'M3 fase', 'Location', 'southwest');
title('(b) Imagem \times oscilador (SNR 30 dB)');

% (c) associação janela-pulso (TCXO)
subplot(2,3,3);
t5 = T5(strcmp(T5.clase, 'TCXO'), :);
Ss = unique(t5.stagger_s); Js = unique(t5.J);
Pm = zeros(numel(Ss), numel(Js));
for i = 1:numel(Ss)
    for j = 1:numel(Js)
        Pm(i,j) = t5.p_exito(t5.stagger_s == Ss(i) & t5.J == Js(j));
    end
end
imagesc(1:numel(Js), 1:numel(Ss), Pm, [0 1]); colormap(gca, parula); axis xy;
for i = 1:numel(Ss)
    for j = 1:numel(Js)
        if Pm(i,j) > 0.6, cc = 'k'; else, cc = 'w'; end
        text(j, i, sprintf('%.2f', Pm(i,j)), 'HorizontalAlignment', 'center', 'FontSize', 7, 'Color', cc);
    end
end
sl = arrayfun(@(x) sprintf('%g ns', x*1e9), Ss, 'UniformOutput', false); sl{1} = '0 (PRF fixa)';
set(gca, 'XTick', 1:numel(Js), 'XTickLabel', Js, 'YTick', 1:numel(Ss), 'YTickLabel', sl);
xlabel('janelas observadas J'); ylabel('stagger S');
title('(c) P(associação correta), TCXO');

% (d) escuta descontínua: sincronismo frente a amostragem da abertura
subplot(2,3,4);
lab = strrep(strrep(strrep(T4.patron, 'periodico ', '1/'), 'aleatorio ', 'p='), 'rafagas ', 'raj. ');
lab = strrep(lab, 'continuo', 'contínuo');
yyaxis left;
b = bar([T4.perd_E2, T4.perd_E3]); b(1).FaceColor = col(3,:); b(2).FaceColor = col(4,:);
ylim([-4 1.5]); ylabel('perda de pico por sincronismo (dB)');
yline(-1, 'r:');
yyaxis right;
plot(1:height(T4), T4.muestreo_dPSLR, 'ko-', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
ylabel('\DeltaPSLR por amostragem da abertura (dB)');
yl = ylim; ylim([min(yl(1), -1), 2*max(yl(2), 1)]);
set(gca, 'XTick', 1:height(T4), 'XTickLabel', lab, 'XTickLabelRotation', 50, 'FontSize', 8);
legend('M2', 'M3', '', 'amostragem', 'Location', 'north', 'NumColumns', 3, 'FontSize', 7);
grid on; title('(d) Padrões de escuta (TCXO, 30 dB)');

% (e) interpolação da fase em lacunas sem sinal direto
subplot(2,3,5);
hold on; box on; hh = gobjects(4,1);
for i = 1:4
    q = T4b(strcmp(T4b.clase, cls{i}), :);
    hh(i) = loglog(q.Tg_s, q.sigma_phi_sim, 'o-', 'Color', col(i,:), 'MarkerFaceColor', col(i,:), 'MarkerSize', 4);
    loglog(q.Tg_s, q.sigma_phi_teoria, '--', 'Color', col(i,:));
end
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
yline(tol_phi, 'r:', 'tolerância', 'LabelHorizontalAlignment', 'left');
xlabel('lacuna T_g sem sinal direto (s)'); ylabel('\sigma_\phi interpolada (rad)');
legend(hh, rot, 'Location', 'southeast', 'FontSize', 7);
title('(e) Interpolação da fase em lacunas');

% (f) erro de navegação dos dois VANTs
subplot(2,3,6); hold on; box on; grid on;
sg = T6.sigma_nav_m*100;
plot(sg, T6.perd_E2, 'd-', 'Color', col(3,:));
plot(sg, T6.perd_E3, 's-', 'Color', col(4,:), 'LineWidth', 1.8);
plot(sg, T6.perd_ideal_reloj, 'k--');
plot(sg, T6.perd_mono, 'o-', 'Color', col(1,:));
yline(-1, 'r:');
xlabel('\sigma_{nav} por eixo, em cada VANT (cm)'); ylabel('perda de pico (dB)');
legend('bi M2', 'bi M3', 'bi relógio ideal', 'monoestático', 'Location', 'southwest', 'FontSize', 7);
title('(f) Erro de navegação (Tx e Rx)');
salva(f, DIR_FIG, DIR_TESE, 'tese_sinc_resumo');
fprintf('fig_tese: pronto (%s)\n', DIR_TESE);

function salva(f, dir_fig, dir_tese, nome)
% Grava em resultados/figs (PNG + PDF) e copia o PDF para a pasta de figuras da tese
guarda_fig(f, dir_fig, nome);
copyfile(fullfile(dir_fig, [nome '.pdf']), fullfile(dir_tese, [nome '.pdf']));
end
