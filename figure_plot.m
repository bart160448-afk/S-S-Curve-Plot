% -------------------------------------------------------------------------
% 3-Point Bending Test Analysis for Paper Figures (Figure 3 & 4)
% 3점 굽힘 시험 데이터 분석 및 논문용 Figure 3, 4 생성 스크립트
%
% 작성일: 2025.12.05 (최종 수정됨 - 대표 시편 자동 선정 알고리즘 탑재)
% -------------------------------------------------------------------------

clear; clc; close all;

%% 1. 기본 설정 및 데이터 로드
filename = '3조.csv';
L = 64.0; b = 12.7; d = 3.0; % Thickness 3.0mm 적용
speeds = [3; 4; 5; 4; 8];

if ~isfile(filename), error('파일을 찾을 수 없습니다: %s', filename); end
rawData = readmatrix(filename);
dataBlock = rawData(4:end, :);
numSpecimens = 5; colsPerSpecimen = 7;

results = zeros(numSpecimens, 4);
curveData = cell(numSpecimens, 1);

% 통계용 보간 축 (Figure 3a용)
common_strain_pct = 0 : 0.01 : 6.0; 
interp_stress_matrix = zeros(length(common_strain_pct), numSpecimens);

%% 2. 데이터 처리 루프
for i = 1:numSpecimens
    colIdx = (i-1) * colsPerSpecimen + 1;
    t = dataBlock(:, colIdx); P = dataBlock(:, colIdx+1); D = dataBlock(:, colIdx+5);
    validMask = ~isnan(t) & ~isnan(P) & ~isnan(D);
    t = t(validMask); P = P(validMask); D = D(validMask);

    % (1) 응력-변형률 계산
    Calc_Stress = (3 * P * L) / (2 * b * d^2); % MPa
    Calc_Strain = (6 * D * d) / (L^2);         % mm/mm
    Calc_Strain_Pct = Calc_Strain * 100;       % %

    % (2) 물성치 도출
    [maxStress, ~] = max(Calc_Stress);
    strainAtBreak = Calc_Strain(end);
    
    % 탄성계수 계산
    startStrain = 0.0052; endStrain = 0.03025;
    linearIdx = find(Calc_Strain >= startStrain & Calc_Strain <= endStrain);
    if length(linearIdx) > 5
        p = polyfit(Calc_Strain(linearIdx), Calc_Stress(linearIdx), 1);
        EB = p(1);
    else
        EB = 0;
    end
    
    results(i, :) = [maxStress, strainAtBreak, EB, t(end)];
    
    % (3) 데이터 저장 (Raw 데이터 보존)
    curveData{i}.Strain_Pct = Calc_Strain_Pct;
    curveData{i}.Stress = Calc_Stress;
    curveData{i}.Modulus = EB;

    % (4) 보간 (Figure 3a의 음영 처리를 위해서만 사용)
    try
        [unique_strain, unique_idx] = unique(Calc_Strain_Pct);
        interp_stress = interp1(unique_strain, Calc_Stress(unique_idx), common_strain_pct, 'linear', NaN);
        interp_stress_matrix(:, i) = interp_stress;
    catch
        interp_stress_matrix(:, i) = NaN;
    end
end

%% 3. 통계 계산 및 대표 시편 자동 선정
mean_stress_curve = mean(interp_stress_matrix, 2, 'omitnan');
std_stress_curve = std(interp_stress_matrix, 0, 2, 'omitnan');
upper_curve = mean_stress_curve + std_stress_curve;
lower_curve = mean_stress_curve - std_stress_curve;

valid_plot_idx = ~isnan(mean_stress_curve) & ~isnan(std_stress_curve);
X_plot = common_strain_pct(valid_plot_idx);
Y_mean = mean_stress_curve(valid_plot_idx);
Y_upper = upper_curve(valid_plot_idx);
Y_lower = lower_curve(valid_plot_idx);

mean_results = mean(results);
std_results = std(results);

% [중요] 대표 시편 자동 선정 알고리즘 (Best Fit to Mean)
% 강도와 탄성계수가 전체 평균과 가장 가까운(오차 거리가 최소인) 시편을 찾습니다.
norm_diff_strength = ((results(:, 1) - mean_results(1)) / mean_results(1)) .^ 2;
norm_diff_modulus = ((results(:, 3) - mean_results(3)) / mean_results(3)) .^ 2;
total_error_score = sqrt(norm_diff_strength + norm_diff_modulus);

[~, repIdx] = min(total_error_score); % 오차가 가장 작은 시편 인덱스 추출

fprintf('--------------------------------------------------\n');
fprintf(' [Representative Specimen Selection]\n');
fprintf(' Selected Specimen: %d (Speed: %d mm/min)\n', repIdx, speeds(repIdx));
fprintf(' Reason: Closest match to mean Strength & Modulus.\n');
fprintf('--------------------------------------------------\n');

%% --- Figure 3: Representative & Properties (Dual Axis Bar Chart) ---
fig3 = figure('Name', 'Figure 3: Results Analysis', 'Color', 'w', 'Units', 'inches', 'Position', [1, 1, 14, 6]);

% (a) Stress-Strain Curve (Left Panel)
subplot(1, 2, 1); hold on; grid on; box on;
% 표준편차 음영
fill_color = [0.85, 0.85, 0.85];
p_std = fill([X_plot, fliplr(X_plot)], [Y_upper', fliplr(Y_lower')], ...
     fill_color, 'EdgeColor', 'none', 'DisplayName', 'Standard Deviation');
% 평균 곡선
p_mean = plot(X_plot, Y_mean, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Mean Curve');
% 대표 시편 곡선
p_rep = plot(curveData{repIdx}.Strain_Pct, curveData{repIdx}.Stress, ...
     'b-', 'LineWidth', 2.5, 'DisplayName', sprintf('Specimen %d (Rep.)', repIdx));

xlabel('Strain (%)', 'FontSize', 16, 'FontWeight', 'bold');
ylabel('Stress (MPa)', 'FontSize', 16, 'FontWeight', 'bold');
title('(a) Stress-Strain Curve', 'FontSize', 20);
legend([p_rep, p_mean, p_std], 'Location', 'southeast', 'FontSize', 16);
xlim([0, 5]); ylim([0, 100]);
set(gca, 'FontSize', 16, 'FontWeight', 'bold');

% (b) Mechanical Properties (Right Panel) - Dual Y-Axis
subplot(1, 2, 2); 
yyaxis left
% Strength Bar
b1 = bar(1, mean_results(1), 0.4, 'FaceColor', [0.5 0.5 0.7], 'DisplayName', 'Mean Strength'); hold on;
errorbar(1, mean_results(1), std_results(1), 'k.', 'LineWidth', 1.5, 'CapSize', 15, 'HandleVisibility', 'off');
% Specimen Point
p_point = plot(1, results(repIdx,1), 'ro', 'MarkerSize', 6, 'LineWidth', 1.5, 'MarkerFaceColor', 'r', 'DisplayName', sprintf('Specimen %d Value', repIdx));
text(1, results(repIdx,1)+5, sprintf('%.1f MPa', results(repIdx,1)), ...
    'Color', 'r', 'FontSize', 16, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
ylabel('Flexural Strength (MPa)', 'FontSize', 16, 'FontWeight', 'bold');
ylim([0, 110]); 
ax = gca; ax.YAxis(1).Color = 'k';

yyaxis right
% Modulus Bar
b2 = bar(2, mean_results(3)/1000, 0.4, 'FaceColor', [0.7 0.5 0.5], 'DisplayName', 'Mean Modulus'); hold on;
errorbar(2, mean_results(3)/1000, std_results(3)/1000, 'k.', 'LineWidth', 1.5, 'CapSize', 15, 'HandleVisibility', 'off');
% Specimen Point
plot(2, results(repIdx,3)/1000, 'ro', 'MarkerSize', 6, 'LineWidth', 1.5, 'MarkerFaceColor', 'r', 'HandleVisibility', 'off');
text(2, results(repIdx,3)/1000 + 0.2, sprintf('%.2f GPa', results(repIdx,3)/1000), ...
    'Color', 'r', 'FontSize', 16, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
ylabel('Flexural Modulus (GPa)', 'FontSize', 16, 'FontWeight', 'bold');
ylim([0, 4.0]); 
ax.YAxis(2).Color = 'k';

set(gca, 'XTick', [1 2], 'XTickLabel', {'Strength', 'Modulus'}, 'FontSize', 16, 'FontWeight', 'bold');
title(sprintf('(b) Mean Properties vs Specimen %d', repIdx), 'FontSize', 20);
grid on; box on;
legend([b1, b2, p_point], 'Location', 'northwest', 'FontSize', 16);

%% --- Figure 4: All Specimens Overlay ---
fig4 = figure('Name', 'Figure 4: Overlay', 'Color', 'w', 'Units', 'inches', 'Position', [1, 1, 8, 6]);
hold on; grid on; box on;

specimenColors = lines(numSpecimens); 

for i = 1:numSpecimens
    modulus_MPa = results(i, 3);
    currentSpeed = speeds(i);
    
    if i == repIdx
        lw = 2.5; ls = '-'; color = 'b';
        displayName = sprintf('Specimen %d (v=%d mm/min, E=%.0f MPa) [Rep]', i, currentSpeed, modulus_MPa);
    else
        lw = 1.0; ls = '-'; color = specimenColors(i, :);
        displayName = sprintf('Specimen %d (v=%d mm/min, E=%.0f MPa)', i, currentSpeed, modulus_MPa);
    end
    
    plot(curveData{i}.Strain_Pct, curveData{i}.Stress, ...
         'LineStyle', ls, 'LineWidth', lw, 'Color', color, ...
         'DisplayName', displayName);
end

xlabel('Flexural Strain (%)', 'FontSize', 20, 'FontWeight', 'bold');
ylabel('Flexural Stress (MPa)', 'FontSize', 20, 'FontWeight', 'bold');
title('Stress-strain curves of all specimens', 'FontSize', 20);
legend('Location', 'northwest', 'FontSize', 16);
set(gca, 'FontSize', 16, 'FontWeight', 'bold');

maxStrainVal = 0;
for i=1:numSpecimens
    if max(curveData{i}.Strain_Pct) > maxStrainVal
        maxStrainVal = max(curveData{i}.Strain_Pct);
    end
end
xlim([0, ceil(maxStrainVal)]); 
ylim([0, 100]);