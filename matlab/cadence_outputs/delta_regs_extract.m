results_file = 'delta_thr_end_va.csv';

% [results, timestamps] = read_histogram(results_file);
data = readtable(results_file, ...
        'VariableNamingRule', 'preserve');

% First column contains timestamps
timestamps = data{:,1};
results = data{1,2:end};

%%
INL = (results - 64)/16;
figure;
plot(INL);
xlabel('threshold')
ylabel('INL')