%==========================================================================

% Code to compute the instrument for the uncertainty based on the price of
% gold as in the paper "Identifying Uncertainty Shocks Using the Price of 
% Gold", Economic Journal, by Michele Piffer and Maximilian Podstawski

% Michele Piffer, m.b.piffer@gmail.com
% https://sites.google.com/site/michelepiffereconomics/
% May 2025, KCL London

% Latest update and extension: May 1, 2025

%==========================================================================

close all
clear
clc

%%% Select what file to load containing the AM and PM gold price data
% namefile = strcat('Download_20210415_Gold_Price.xls'); 
% namefile = strcat('Download_20250407_Gold_Price.xls'); 
namefile = strcat('Download_20250430_Gold_Price.xls'); 


%%% Select folder where to store Figure
outputpath = strcat('Figures\'); 


nfig = 0;


%% IMPORT THE DATA for intradaily gold price

data = xlsread(namefile,'Rearranged'); 

year_temp  = data(:,1);
month_temp = data(:,2);
day_temp   = data(:,3);
data_temp  = data(:,4:5);


% AM data, only when a quote is available
temp = isnan(data_temp(:,1))==0;

year_subAM  = year_temp(temp);
month_subAM = month_temp(temp);
day_subAM   = day_temp(temp);
USD_subAM   = data_temp(temp,1);

% PM data, only when a quote is available
temp = isnan(data_temp(:,2))==0;

year_subPM  = year_temp(temp);
month_subPM = month_temp(temp);
day_subPM   = day_temp(temp);
USD_subPM   = data_temp(temp,2);


%% CREATE a TIMELINE including two observations for each calendar day, 
% irrespectively on whether an action took place or not

time_line = xlsread(namefile,'Timeline'); 


% timeline including 1 obs. per day
T            = size(time_line,1);
year_full    = time_line(:,1);
month_full   = time_line(:,2);
day_full     = time_line(:,3);


assert( month_full(1) == 1 &&  day_full(1) == 1)
timeaxis_full = [];
for yy = min(year_full):max(year_full)
    step1 = sum(year_full == yy);
    step2 = linspace(yy, yy+1-1/step1, step1)';
    timeaxis_full = [timeaxis_full; step2];
end
 
% keep only the subset until the last available quote
step = find(year_full == year_temp(end) & month_full == month_temp(end) & day_full == day_temp(end));
T             = step;
year_full     = year_full(1:T);
month_full    = month_full(1:T);
day_full      = day_full(1:T);
timeaxis_full = timeaxis_full(1:T);

% timeline including 2 obs.s per day, i.e. AM and PM
year_full_long  = kron(year_full,  ones(2,1));
month_full_long = kron(month_full, ones(2,1));
day_full_long   = kron(day_full,   ones(2,1));

am_full_long    = kron(ones(T,1), [1;0]); % takes value 1 for AM 

T_long = size(year_full_long,1);

timeaxis_full_long = kron(timeaxis_full,   ones(2,1));


%% CREATE a single series for the Gold price with two observations per day, 
% NaN when not available

GoldPrice_long = 10000*ones(T_long,1);

for t = 1:T_long 
    if am_full_long(t) == 1 % t corresponds to an AM
        
           % check that we do have a price quote for this date
           cond1 = year_subAM  == year_full_long(t);
           cond2 = month_subAM == month_full_long(t);
           cond3 = day_subAM   == day_full_long(t);       
        
           cond = cond1 & cond2 & cond3;
           sum(cond); % 1 if we have a value for this t, 0 otherwise
           assert(sum(cond) >= 0 && sum(cond) <= 1)  
    
           if sum(cond) == 1 
               cond4 = year_subAM  == year_full_long(t) & ... 
                       month_subAM == month_full_long(t) & ...
                       day_subAM   == day_full_long(t);
               index = find(cond4);       
               GoldPrice_long(t) = USD_subAM(index);   
               
           elseif sum(cond) == 0
               GoldPrice_long(t) = NaN;
           else
               display('STOP: Something went wrong') 
           end           
           
           
    elseif am_full_long(t) == 0 % t corresponds to a PM
           % check that we do have a price quote for this year
           cond1 = year_subPM  == year_full_long(t);
           cond2 = month_subPM == month_full_long(t);
           cond3 = day_subPM   == day_full_long(t);       
        
           cond = cond1 & cond2 & cond3;
           sum(cond);
           assert(sum(cond) >= 0 && sum(cond) <= 1)  
    
           if sum(cond) == 1 % pick the corresponding value
               cond4 = year_subPM  == year_full_long(t) & ...
                       month_subPM == month_full_long(t) & ...
                       day_subPM   == day_full_long(t);
               index = find(cond4);       
               GoldPrice_long(t) = USD_subPM(index);   
               
           elseif sum(cond) == 0
               GoldPrice_long(t) = NaN;
           else
               display('STOP: Something went wrong') 
           end  
    end
end

summary_price_long = [year_full_long, ...
                      month_full_long, ...
                      day_full_long, ...
                      am_full_long, ...
                      GoldPrice_long];

asdasdasd

%% Import EVENTS 
events_when              = xlsread('Events_Database.xlsx', 2, 'E2:H125');
[~,~,events_what]        = xlsread('Events_Database.xlsx', 2, 'I2:I125'); 
events_what              = cellstr(events_what)
events_filter            = xlsread('Events_Database.xlsx', 2, 'J2:N125');
[~,~,events_filter_what] = xlsread('Events_Database.xlsx', 2, 'J1:N1'); 
events_filter_what       = events_filter_what';
N_events                 = size(events_what,1);



%% COMPUTE variations along events

% Arrays to store relevant variables
associated_variations_daily      = zeros(T,1);        % contains variations for each event, including NaN if calendar day did not feature an event
associated_variations_eventsdays = zeros(N_events,1); % contains variations for each event, only reporting days of events

% Determine width of the windows for the plot, including NaN observations, around the event 
% window_pre = 50;
window_pre = 40;
window_post = 40;
time_step = -window_pre : 1 : window_post;

window_pre_nogaps  = 10; % when excluding gaps corresponding to NaNs in the figure
window_post_nogaps = 10;

% Used for the plots
show_all                = NaN*ones(N_events, window_pre + window_post + 1,1); % used for plots
position_exactevent_all = NaN*ones(N_events,1);

events_filter_vec        = NaN*ones(T,size(events_filter,2));

for i = 1:N_events
    event_studied = i;
    events_what(event_studied);
        
    % Isolate and store variation of the intradaily gold price around the event
    index = year_full_long  == events_when(event_studied,1) & ...
            month_full_long == events_when(event_studied,2) & ...    
            day_full_long   == events_when(event_studied,3); 

    assert(sum(index) == 2)      % we should have a slot for an AM and a slot for a PM, independently on whether we have a value for each
    position = min(find(index)); % by convention we start from AM
    
    show_all(i,:) = GoldPrice_long(position-window_pre : position+window_post);
    
    % Set when event occurred relative to Gold fixing
    if events_when(event_studied,4) == 1       % before AM fix
        position_exactevent = -0.5;
    elseif events_when(event_studied,4) == 2   % between AM and PM fix
        position_exactevent = 0.5;    
    elseif events_when(event_studied,4) == 3   % after PM fix
        position_exactevent = 1.5;
    end
    position_exactevent_all(i) = position_exactevent;
           
    % Compute proxy as difference between the one before and the one after
    if events_when(event_studied,4) == 1   % take until before AM
        Pre_vec  = GoldPrice_long(position-window_pre : position - 1);
        Post_vec = GoldPrice_long(position : position+window_post);  
        
    elseif events_when(event_studied,4) == 2   % take until AM
        Pre_vec  = GoldPrice_long(position-window_pre : position);
        Post_vec = GoldPrice_long(position + 1 : position+window_post);      

    elseif events_when(event_studied,4) == 3   % take until PM
        Pre_vec  = GoldPrice_long(position-window_pre : position+1);
        Post_vec = GoldPrice_long(position + 2 : position+window_post);     
        
    end

    Pre_vec = Pre_vec(isnan(Pre_vec) == 0);
    Pre = Pre_vec(end);
    Post_vec = Post_vec(isnan(Post_vec) == 0);
    Post = Post_vec(1); 
        
    % store along vector containing observations only for the event days
    associated_variations_eventsdays(event_studied,1) = (Post - Pre)/Pre; 

    % store along vector containing observations for every calendar day    
    index = year_full  == events_when(event_studied,1) & ...
            month_full == events_when(event_studied,2) & ...    
            day_full   == events_when(event_studied,3); 
    assert(sum(index) == 1)
    position = find(index);   
    associated_variations_daily(position,1) = (Post - Pre)/Pre;
    
    events_filter_vec(position,:) = events_filter(i,:); 

end


% set associated_variations_daily = NaN if the corresponding price was not available in that period
cond = isnan(GoldPrice_long(am_full_long==1));
step = associated_variations_daily(:,1);
assert( size(cond,1) == size(step,1) )
assert( size(cond,2) == size(step,2) )
step(cond) = NaN;
associated_variations_daily(:,1) = step;

% to display summaries
summary_variations_daily =  [year_full, month_full, day_full, associated_variations_daily]; 
summary_variations_events = [events_when(:,1:3), associated_variations_eventsdays];                      
events_what;


%% CUMULATIVE variables, to compute Gertler and Karadi aggregation later. Only for baseline events and intradaily measure

sum_within_past_30_days = zeros(T,1); % will imply a 0 first observation, although it should be NaN. No big difference
criteria = 1; % baseline specification of the events
events_filter_what(criteria);
   
cond = events_filter_vec(:,criteria) == 1;
step = associated_variations_daily(:).*cond;
step(isnan(step)) = 0;
for t = 31:T
    sum_within_past_30_days(t) = sum(step(t-30+1:t));
end


%% COMPUTE MONTHLY PROXY

year_proxy_monthly     = kron((min(year_full):1: max(year_full))',ones(12,1));
month_proxy_monthly    = kron(ones(max(year_full) - min(year_full)+1,1),(1:1:12)');
timeaxis_proxy_monthly = [year_proxy_monthly(1) : 1/12 : year_proxy_monthly(end) + 11/12];

T_monthly = find(year_proxy_monthly == year_full(end) & month_proxy_monthly == month_full(end))
year_proxy_monthly     = year_proxy_monthly(1:T_monthly);
month_proxy_monthly    = month_proxy_monthly(1:T_monthly);
timeaxis_proxy_monthly = timeaxis_proxy_monthly(1:T_monthly);
   
assert(length(year_proxy_monthly)     == T_monthly);
assert(length(month_proxy_monthly)    == T_monthly);
assert(length(timeaxis_proxy_monthly) == T_monthly)

names_events_included = char('baseline events, unweighted sum', ...
                             'baseline events, Gertler and Karadi aggregation');


names_events_included = cellstr(names_events_included)
N_events_included     = size(names_events_included,1);

proxy_monthly_all = zeros(T_monthly, N_events_included); 
                     
numb_events_that_month = zeros(T_monthly,1); % since each month could include more than one event

for yyy = min(year_proxy_monthly):max(year_proxy_monthly)
    for mmm = min(month_proxy_monthly):max(month_proxy_monthly)
       
            % Select event(s) for this year and month
            cond_time = events_when(:,1) == yyy & events_when(:,2) == mmm;
            numb_events_that_month(year_proxy_monthly == yyy & month_proxy_monthly == mmm) = sum(cond_time);

            % 1) using only events from baseline selection, unweighted sum
            names_events_included(2); 
            criteria = 1;
            events_filter_what(criteria);
            cond_what = events_filter(:,criteria)==1;
            cond = cond_time.*cond_what;
            proxy_monthly_all(year_proxy_monthly == yyy & month_proxy_monthly == mmm,1) = ...
                                                    sum(associated_variations_eventsdays(cond == 1));            

            
            % 2) using only events from baseline selection, Gertler and Karadi aggregation
            cond_time2 = year_full == yyy & month_full == mmm;
            step = sum_within_past_30_days.*cond_time2;
            step2 = step(step ~= 0);
            proxy_monthly_all(year_proxy_monthly == yyy & month_proxy_monthly == mmm,2) = sum(step2)/30;           
        
    end
end

summary_proxy_monthly_baselineevents = [year_proxy_monthly, month_proxy_monthly, numb_events_that_month, proxy_monthly_all];


%% Save the generated proxy

% As Matlab file
save('Instrument', 'year_proxy_monthly', 'month_proxy_monthly', 'timeaxis_proxy_monthly', 'proxy_monthly_all', 'names_events_included')

% As Excel file
temp = [year_proxy_monthly, month_proxy_monthly, proxy_monthly_all];
xlswrite('Instrument',temp)


%% FIGURE price of gold

nfig = nfig + 1;
figure(nfig)

index_sum = plot(timeaxis_full_long, GoldPrice_long, 'b', 'Linewidth', 1); hold on
axis([timeaxis_full_long(1) timeaxis_full_long(end) -Inf Inf])
% % % legend([index_sum index_GK], 'Unweighted sum', 'Gertler and Karadi aggregation', 'Location', 'southeast', 'interpreter','latex')
set(gca,'box','off')
grid
xlabel('day (AM and PM)', 'interpreter','latex')
title('Price of gold', 'interpreter','latex')

set(gcf, 'PaperPositionMode', 'auto');
set(gcf,'Position',[0 0 800*.7 400*.7])
movegui('northwest')

print(strcat(outputpath, 'Price_of_gold'), '-dpdf') 


%% FIGURE compare proxies 

nfig = nfig + 1;
figure(nfig)

index_sum = plot(timeaxis_proxy_monthly, 100*proxy_monthly_all(:,1), 'b', 'Linewidth', 2); hold on
index_GK  = plot(timeaxis_proxy_monthly, 100*proxy_monthly_all(:,2), 'r'); hold on
axis([timeaxis_proxy_monthly(1) timeaxis_proxy_monthly(end) -Inf Inf])
legend([index_sum index_GK], 'Unweighted sum', 'Gertler and Karadi aggregation', 'Location', 'southeast', 'interpreter','latex')
set(gca,'box','off')
grid
xlabel('months', 'interpreter','latex')
title('Monthly proxy', 'interpreter','latex')

set(gcf, 'PaperPositionMode', 'auto');
set(gcf,'Position',[0 0 800*.7 400*.7])
movegui('northwest')


print(strcat(outputpath, 'Proxy'), '-dpdf') 


%% FIGURE of gold price and distribution of events

grey  = [0.8,0.8,0.8]; 
grey2 = [0.6,0.6,0.6];
grey3 = [0.7,0.7,0.7];

criteria = 1;
events_filter_what(criteria);

nfig = nfig + 1;
figure(nfig)
    subplot(2,1,1)
for i = 1:N_events
    
    event_studied = i;
    
    % Isolate and store variation of the gold price around the event
    index = year_full_long  == events_when(event_studied,1) & ...
            month_full_long == events_when(event_studied,2) & ...    
            day_full_long   == events_when(event_studied,3); 
    
    position = min(find(index)); % takes AM for each event. The actual difference takes into account position within day
    set(gca,'box','off')

    line('XData', [timeaxis_full_long(position) timeaxis_full_long(position)], ...
         'YData', [min(GoldPrice_long) GoldPrice_long(position)], ...
         'LineStyle', '-','LineWidth', 1, 'Color', grey), hold on
end
plot(timeaxis_full_long, GoldPrice_long, 'k', 'Linewidth', 2), hold on
title('Price of gold vs. all events', 'interpreter','latex')
ylabel('US Dollars per ounce', 'interpreter','latex')
axis tight
grid

    subplot(2,1,2)
for i = 1:N_events
    
    if events_filter(i,criteria)==1 
        event_studied = i;

        % Isolate and store variation of the gold price around the event
        index = year_full_long  == events_when(event_studied,1) & ...
                month_full_long == events_when(event_studied,2) & ...    
                day_full_long   == events_when(event_studied,3); 

        position = min(find(index)); % takes AM for each event. The actual difference takes into account position within day
        set(gca,'box','off')

        line('XData', [timeaxis_full_long(position) timeaxis_full_long(position)], ...
             'YData', [min(GoldPrice_long) GoldPrice_long(position)], ...
             'LineStyle', '-','LineWidth', 1, 'Color', grey), hold on
     
    end
end
plot(timeaxis_full_long, GoldPrice_long, 'k', 'Linewidth', 2), hold on
title('Price of gold vs. baseline events', 'interpreter','latex')
ylabel('US Dollars per ounce', 'interpreter','latex')
xlabel('Time (bi-daily)', 'interpreter','latex')
axis tight
grid


set(gcf, 'PaperPositionMode', 'auto');
set(gcf,'Position',[0 0 800*.7 700*.7])
movegui('north')

print(strcat(outputpath, 'Price_of_gold_events'), '-dpdf') 


%% One FIGURE for a selection of events

interesting_events = [10, 20, 56, 84];

nfig = nfig + 1;
figure(nfig)
for j = 1:length(interesting_events)
       
g = interesting_events(j);       
     subplot(ceil(length(interesting_events)/2),2,j)
               
%      % Comment in if show gaps when no trading occurred
%          plot(time_step, show_all(g,:),'.-', 'Linewidth', 2), hold on
%          line('XData', [position_exactevent_all(g) position_exactevent_all(g)], 'YData', [min(show_all(g,:)) max(show_all(g,:))], 'LineStyle', '-','LineWidth', 1, 'Color','r')

     
%      % Comment in if take gaps out
         step_nogaps_pre = show_all(g,time_step <= position_exactevent_all(g));
         step_nogaps_pre = step_nogaps_pre(isnan(step_nogaps_pre) == 0);
         step_nogaps_post = show_all(g,time_step >= position_exactevent_all(g));
         step_nogaps_post = step_nogaps_post(isnan(step_nogaps_post) == 0);
         show_use = [step_nogaps_pre(end-window_pre_nogaps+1:end), step_nogaps_post(1:window_post_nogaps+1)];
         show_use = show_use*100/show_use(window_pre_nogaps);
         time_step_use = [-window_pre_nogaps:1:window_post_nogaps];
         plot(time_step_use, show_use,'.-', 'Linewidth', 1, 'Markersize', 14), hold on
         line('XData', [-0.5 -0.5], 'YData', [min(show_use) max(show_use)], 'LineStyle', '-','LineWidth', 1, 'Color','r')

         
     % Title
     str1 = int2str(events_when(g,1));
     str2 = int2str(events_when(g,2));
     str3 = int2str(events_when(g,3));
     event_date = strcat(str3, '.', str2, '.', str1); % format: dd.mm.yyyy
     associated_perc_variation_step = associated_variations_eventsdays(g)*100; 
     associated_perc_variation_step2 = sprintf('%.2f', round(associated_perc_variation_step*10000)/10000);            
     variation = sprintf('Gold price variation: %s%%', associated_perc_variation_step2  );
     title([events_what(g), event_date, variation ], 'interpreter','latex'), hold on
     if j == 1 || j == 3
        ylabel('$/ounce', 'FontAngle','italic', 'interpreter','latex')
     end
     if j >=3
        xlabel('Distance from first auction from the event', 'FontAngle','italic', 'interpreter','latex')
     end
     grid
     axis tight
     set(gca,'box','off')

end
set(gcf,'Position',[0 0 1100*.7 750*.7])
movegui('northwest')
set(gcf, 'PaperPositionMode', 'auto');



%% FIGURES, for all events

plots_per_page = 8; x = 4  ; y = 2;
N_fig = ceil(N_events/plots_per_page); % # of figures with plots

for n = 1:N_fig   
 figure(nfig + n)
   for j = 1:plots_per_page
       
       g = (n-1)*plots_per_page + j;
       if g <= N_events % so that it gives no problem if last figure has less than "plots_per_page" figures
       
               subplot(x,y,j)
               
%      % Comment in if show gaps when no trading occurred
%             plot(time_step, show_all(g,:),'.-', 'Linewidth', 2), hold on
%             line('XData', [position_exactevent_all(g) position_exactevent_all(g)], 'YData', [min(show_all(g,:)) max(show_all(g,:))], 'LineStyle', '-','LineWidth', 1, 'Color','r')

           
%      % Comment in if take gaps out
            step_nogaps_pre = show_all(g,time_step <= position_exactevent_all(g));            
            step_nogaps_pre = step_nogaps_pre(isnan(step_nogaps_pre) == 0);
            step_nogaps_post = show_all(g,time_step >= position_exactevent_all(g));
            step_nogaps_post = step_nogaps_post(isnan(step_nogaps_post) == 0);
            show_use = [step_nogaps_pre(end-window_pre_nogaps+1:end), step_nogaps_post(1:window_post_nogaps+1)];
            time_step_use = [-window_pre_nogaps:1:window_post_nogaps];
            plot(time_step_use, show_use,'.-', 'Linewidth', 1, 'Markersize', 14), hold on
            line('XData', [-0.5 -0.5], 'YData', [min(show_use) max(show_use)], 'LineStyle', '-','LineWidth', 1, 'Color','r')
     
            % Title
            str1 = int2str(events_when(g,1));
            str2 = int2str(events_when(g,2));
            str3 = int2str(events_when(g,3));
            event_date = strcat(str3, '.', str2, '.', str1); % format: dd.mm.yyyy
            associated_perc_variation_step = associated_variations_eventsdays(g)*100; 
            associated_perc_variation_step2 = sprintf('%.2f', round(associated_perc_variation_step*10000)/10000);            
            variation = sprintf('Gold price variation: %s%%', associated_perc_variation_step2  );
            title([events_what(g), event_date, variation ]), hold on

            grid
            set(gca,'box','off')
            axis tight
            set(gcf, 'numbertitle', 'off', 'name', 'Event Analysis, Gold Price (USD)')
            
             if j == 1 || j == 3 || j == 5 || j == 7
                ylabel('$/ounce', 'FontAngle','italic')
             end
             if j >=7
                xlabel('Distance from first gold price after the event', 'FontAngle','italic')
             end
             
       end
   end
   
set(gcf,'Position',[0 0 1100*.7 950*.7])
movegui('northwest')
set(gcf, 'PaperPositionMode', 'auto');


print(strcat(outputpath,['AllEvents_'  num2str(n)]) , '-dpdf') 


end

