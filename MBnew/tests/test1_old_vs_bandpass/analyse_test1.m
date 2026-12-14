function analyse_test1(sub)
% Summary figures and table for test 1 (reads data/*.mat).
% sub: '' (pushed runs) or 'from_rest'
base = fileparts(mfilename('fullpath'));
addpath(fullfile(base,'..','common'), fullfile(base,'..','..','analysis'));
here = fullfile(base, sub);
ratios = [0.92 0.95 0.97 0.99]; models = {'old','bandpass'};
for i = 1:2
    for k = 1:4
        D(i,k) = load_run(fullfile(here,'data',sprintf('%s_mem%02d.mat',models{i},round(100*ratios(k)))));
    end
end
Ro = [];
if exist(fullfile(here,'data','oldfixedpoint_mem99.mat'),'file')
    Ro = load_run(fullfile(here,'data','oldfixedpoint_mem99.mat'));
end
% speed against memory (no flow in this test)
f = figure('Position',[50 50 800 500],'Visible','off'); hold on
for i = 1:2
    errorbar(ratios, abs([D(i,:).ux_lab]), [D(i,:).ux_std], 'o-','LineWidth',1.5);
end
xlabel('\Gamma/\Gamma_F'); ylabel('steady walking speed [mm/s]'); grid on
if ~isempty(Ro)
    plot(0.99, abs(Ro.ux_lab), 'ks','MarkerSize',9);
    legend('old kernel','band-pass','old, fixed-point \partial_\tau h','Location','best');
else
    legend('old kernel','band-pass','Location','best');
end
exportgraphics(f, fullfile(here,'figures','speed_vs_memory.png'),'Resolution',130); close(f)
% heatmaps: rows = model, columns = memory
heat_panels(D, {'old','band-pass'}, arrayfun(@(r) sprintf('\\Gamma/\\Gamma_F = %.2f',r), ratios,'uni',0), ...
    'drop-centred wavefield at carrier phase cos = 1', fullfile(here,'figures','heatmaps.png'));
% line cut through the drop along the walking direction
f = figure('Position',[50 50 1100 700],'Visible','off'); tiledlayout(2,2)
for k = 1:4
    nexttile; hold on
    for i = 1:2
        [~,j0] = min(abs(D(i,k).heat.y));
        plot(D(i,k).heat.x, D(i,k).heat.h_um(j0,:), 'LineWidth',1.2);
    end
    title(sprintf('\\Gamma/\\Gamma_F = %.2f',ratios(k))); xlabel('(x - x_{drop})/\lambda_F'); ylabel('h [\mum]'); grid on
end
legend('old kernel','band-pass')
exportgraphics(f, fullfile(here,'figures','wave_linecut.png'),'Resolution',130); close(f)
% table
fid = fopen(fullfile(here,'results.csv'),'w');
fprintf(fid,'run,ratio,speed_mm_s,speed_std,impacts_per_TF,phase_mod_pi,Me_wave\n');
all = [D(1,:) D(2,:) Ro];
for k = 1:numel(all)
    r = all(k);
    fprintf(fid,'%s,%.2f,%.3f,%.3f,%.3f,%.3f,%.1f\n', r.cfg.name, r.cfg.ratio, abs(r.ux_lab), r.ux_std, r.impacts_per_TF, r.Phi_mean_modpi, r.Me_wave);
end
fclose(fid);
end
