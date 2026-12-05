clc,clear



%------------- n30_k12 ------------------
% {
%% theta1
%flag = 0;


%else 
    
clc,clear
flag=1;
rep = 50;


%---------------------------
% New method data (ECD)
load('AMI_ecd.mat')
ECD_s1d1 = AMI_score(1:rep)';
Data(:,1,1) = ECD_s1d1; 

load ('AMI_ls.mat')
LSK_true_s1d1 = ami_ls(1:rep)'; 

%load ('AMI_rls.mat')
load ('AMI_rls_new.mat')
KRMK_true_s1d1 = ami_rls(1:rep)';
Data(:,2,1) = LSK_true_s1d1;
Data(:,3,1) = KRMK_true_s1d1; 
 
%---------------------------

load ('AMI_mlbic.mat')
%load ('AMI_mltrue.mat')
ML_BIC_s1d1 = AMI_score(1:rep)';     
Data(:,4,1) = ML_BIC_s1d1; 
%---------------------------

load ('AMI_mltrue.mat')
ML_true_s1d1 = AMI_score(1:rep)';   
Data(:,5,1) = ML_true_s1d1; 
%---------------------------

%load ('sfmm_theta1_def1201_n30_k12_snr1_it4000.mat')
load ('params_sfmm.mat')
for i=1:rep
    score(1,i)=params_mc(i).para_temp.AMI_score_repmc; 
    K_all(1,i)=params_mc(i).para_temp.K_repmc;  
end
SFMM_s1d1 = score';
Data(:,6,1) = SFMM_s1d1;  
 

load ('params_bdpmm.mat')
for i=1:rep
    score(1,i)=params_mc(i).para_temp.AMI_score_repmc; 
    K_all(1,i)=params_mc(i).para_temp.K_repmc;  
end
DPLRMM_s1d1 = score';
Data(:,7,1) = DPLRMM_s1d1; 

 

% 预定义颜色（R2018a不支持十六进制，改用RGB）
colors = [
    0.00  0.45  0.74;    % Target1: 蓝
    0.85  0.33  0.10;    % Target2: 橙 
    0.47  0.67  0.19;    % Target3: 绿
    0.75  0.00  0.75;    % Target4: 紫
    0.93  0.69  0.13;    % Target5: 金
    0.30  0.75  0.93;    % Target6: 浅蓝
    0.64  0.08  0.31;    % Target7: 深红
    %0.8   0.00  0.00;    % Target7: 暗红
    %0.00  0.80  0.00     % Target9: Dark Green (new)
];

%end
%% 2. 定义子图布局和标签
target_labels = {'ECD(T)','LS-K(T)','KRM-K(T)','ML(BIC)','ML(T)','SFMM','BDPMM'}; % 简写标签防重叠

%% Plot boxplot
curr_data = Data(:,:,1);   % 50 x 7

figure('Color','w','Position',[100 100 900 450]);

boxplot(curr_data, ...
    'Labels', target_labels, ...
    'Widths', 0.7, ...
    'Symbol', 'ro');

hold on
grid on
box on

% Find box objects
hBox = findobj(gca,'Tag','Box');

% MATLAB returns them in reverse order, so flip
hBox = flipud(hBox);

% Find median lines
hMedian = findobj(gca,'Tag','Median');
hMedian = flipud(hMedian);

% Color each box
for k = 1:length(hBox)
    patch(get(hBox(k),'XData'), get(hBox(k),'YData'), colors(k,:), ...
        'FaceAlpha', 0.6, ...
        'EdgeColor', colors(k,:), ...
        'LineWidth', 2);
end

% Hide original median lines and plot red "+"
for k = 1:length(hMedian)
    y_med = get(hMedian(k),'YData');
    median_value = y_med(1);

    set(hMedian(k), 'Visible', 'off');

    plot(k, median_value, '+', ...
        'Color', 'r', ...
        'MarkerSize', 10, ...
        'LineWidth', 2);
end

% Make whiskers/caps thicker
set(findobj(gca,'Tag','Whisker'),'LineWidth',1.2);
set(findobj(gca,'Tag','Cap'),'LineWidth',1.2);
set(findobj(gca,'Tag','Outliers'),'MarkerSize',5);

% ylabel('AMI','FontSize',13)
% xlabel('Methods','FontSize',13)
% title('Boxplot of AMI Scores','FontSize',14)

set(gca,'FontSize',12)
xtickangle(40)
ylim([0 1.02])

hold off 

 

