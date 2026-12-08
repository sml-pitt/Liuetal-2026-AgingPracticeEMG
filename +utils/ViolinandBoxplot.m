function ViolinandBoxplot(data,color,bandwidth,plotIndivFlag,plotMean,position)

% this function generates a side by side of a violin plot of the data
% and the box plot. By default it will plot the individual data points
% across the box plot as well as the mean as a darker and bigger data
% point.
% Color has to ba an RGB array

data=data(:);

if nargin<3 || isempty(bandwidth)
    bandwidth=1.06*nanstd(data)*length(data)^(-1/5); % Chosen with Silverman's rule  
end

if nargin<4 || isempty(plotIndivFlag)    
    plotIndivFlag=1;
end

if nargin<5 || isempty(plotMean)
    plotMean=1;
end

if nargin<6 || isempty(position)
    position=1;
end

% Width and scaling factor
if position>100
    w=100;
elseif position<10
    w=0.5;
end

%% KDE (kernel density estimation) for the violin plot

[f,xi]=ksdensity(data(:),'Bandwidth',bandwidth);

% DEBUG: Print KDE results
    % fprintf('  KDE results:\n');
    % fprintf('    Xi range: %.6f to %.6f\n', min(xi), max(xi));
    % fprintf('    F range: %.6f to %.6f\n', min(f), max(f));
    % fprintf('    Max f: %.6f\n', max(f));
    
    % f=f/max(f)*w; % Scale width
    
    % fprintf('    Scaled f range: %.6f to %.6f\n', min(f), max(f));

f=f/max(f)*w;  % Scale width

% histogram(data(:), 'Normalization', 'pdf');
% hold on;
% plot(xi,f,'-r','LineWidth',2);
% hold off;
% 
% title('Histogram vs KDE 1.75 m/s group');
% xlabel('Data Value');
% ylabel('Probability Density');


% Plot half-violin with patch
x_patch=[position-w*ones(size(f)),position-w-f];
y_patch=[xi,flipud(xi)]; %lr

% Plot the actual violin
patch(x_patch,y_patch,color, ...
    'FaceAlpha',0.4, ...
    'EdgeColor','none','handlevisibility','off'); %skip legend

%% Make the boxplot

if plotIndivFlag
    % Individual data points (jittered)
    jitter=(rand(size(data))-0.5)*w*2;
    scatter(position+jitter,data,30,color,'filled','MarkerFaceAlpha',0.4,'handlevisibility','off'); %skip legend
end

% Boxplot manually
q=quantile(data,[0.25 0.5 0.75]);
IQR=q(3)-q(1);
whisker_low=max(min(data),q(1)-1.5*IQR);
whisker_high=min(max(data),q(3)+1.5*IQR);

% Draw box
rectangle('Position',[position-w/2,q(1),w,IQR],'EdgeColor',color,'LineWidth',1.5,'handlevisibility','off'); %skip legend

% Draw median line
line([position-w/2,position+w/2],[q(2),q(2)],'Color',color,'LineWidth',2,'handlevisibility','off'); %skip legend

% Whiskers
line([position,position],[whisker_low,q(1)],'Color',color,'LineWidth',1,'handlevisibility','off'); %skip legend
line([position, position],[q(3),whisker_high],'Color',color,'LineWidth',1,'handlevisibility','off');%skip legend

% Mean dot
if plotMean
    mean_val=mean(data,'omitnan');
    scatter(position,mean_val,50,'d','MarkerEdgeColor','k','MarkerFaceColor',color,'DisplayName','Mean'); %skip legend; % change from d to 0 if you want to change the marker shape
end

end