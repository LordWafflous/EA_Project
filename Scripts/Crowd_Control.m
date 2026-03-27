function [results] = Crowd_Control(populationSize, crossoverProb, outputFolder)
    
    % Var
    global var;
    var.d = [1300,900,1200,1100,1500,1600,900,900,600,1150,1200,650,1050,1200,900,850,3000]; %num of stations, distance
    var.P = [6000,16000,21000,14000,11000,10000,10000,11000,10000,9000,10000,19000,21000,15000,11000,9000,7000,3000]; %num of working hours, crowd
    var.C = 2160; %capacity
    var.sized = 17;
    var.sizeP = 18;

    %% Solution representation
    global schedule;
    schedule = struct(...
        'v', [], ...          %%Speed
        'T', [], ...          %%Num of Trains
        'f1', [], ...         % (var.d * var.P) / (schedule.T * schedule.v * var.C)
        'f2', [], ...         % schedule.T * (schedule.v ^ 2)
        'F1', [], ... 
        'F2', [], ... 
        'rank', [], ...       %% Rank of the solution (pareto front)
        'distance', [], ...    %% Local crowding distance of the solution
        'number', [] ...
    );

    global algo;
    algo.N = populationSize; %%population size
    algo.generations = 100;
    algo.cp = crossoverProb; %%probabilitiy of cross joever between 0 and 1
    algo.nc = 5; %that thing in bsx
    algo.mc = 0.2; %mutation chance between 0 and 1
    algo.initial_mc = algo.mc;
    algo.adaptive = false;
    algo.nm = 20;%that thing in polnomial mutation
    algo.current_gen = 0;

    algo.lbv = 20;
    algo.ubv = 90;
    algo.lbT = 1;
    algo.ubT = 40;

    if mod(algo.N,2) == 1
        algo.N = algo.N + 1;
    end

    results = struct();
    results.populationSize = populationSize;
    results.crossoverProb = crossoverProb;
    results.generationData = struct('generation', {}, 'bestF1', {}, 'bestF2', {}, 'paretoFront', {});

    tic;

    pop = randomPopulation();
    fit_pop = evaluate(pop);

    results.generationData(1).generation = 0;
    [results.generationData(1).bestF1, results.generationData(1).bestF2, results.generationData(1).paretoFront] = extractParetoFront(fit_pop);

    %%while loop with gen count should go here idk like 100 generations
    %%maybe?
    for i = 1:algo.generations
        select_pop = selection(fit_pop);
        double_pop = variation(select_pop, fit_pop);
        joe_pop = evaluate(double_pop);
        fit_pop = survivor(joe_pop);
        if mod(i, 50) == 0 || i == algo.generations
            results.generationData(end+1).generation = i;
            [results.generationData(end).bestF1, results.generationData(end).bestF2, results.generationData(end).paretoFront] = extractParetoFront(fit_pop);
            plotAndSave(fit_pop, outputFolder, i);
        end
        algo.current_gen = i;
    end
    
    results.executionTime = toc;
    
    finalParetoFront = [];
    for i = 1:populationSize
        if fit_pop{18,17,i}.rank == 1
            solution = struct();
            solution.F1 = fit_pop{18,17,i}.F1;
            solution.F2 = fit_pop{18,17,i}.F2;
            solution.v_matrix = zeros(18, 17);
            solution.T_matrix = zeros(18, 17);
            for time = 1:18
                for station = 1:17
                    solution.v_matrix(time, station) = fit_pop{time, station, i}.v;
                    solution.T_matrix(time, station) = fit_pop{time, station, i}.T;
                end
            end
            finalParetoFront = [finalParetoFront; solution];
        end
    end
    results.finalParetoFront = finalParetoFront;
    
    results.hypervolume = calculateHypervolume(results.generationData);
    
    generateSummaryPlots(results, outputFolder);

    spy();
end

function [bestF1, bestF2, paretoFront] = extractParetoFront(fit_pop)
    global algo;
    
    paretoFront = [];
    bestF1 = inf;
    bestF2 = inf;
    
    for i = 1:algo.N
        if fit_pop{18,17,i}.rank == 1
            solution = [fit_pop{18,17,i}.F1, fit_pop{18,17,i}.F2];
            paretoFront = [paretoFront; solution];
            
            % Track best values
            if fit_pop{18,17,i}.F1 < bestF1
                bestF1 = fit_pop{18,17,i}.F1;
            end
            if fit_pop{18,17,i}.F2 < bestF2
                bestF2 = fit_pop{18,17,i}.F2;
            end
        end
    end
end

function plotAndSave(fit_pop, outputFolder, generation)
    % Plot and save current population state
    global algo;
    
    % Initialize arrays to collect data
    F1_all = zeros(algo.N, 1);
    F2_all = zeros(algo.N, 1);
    rank_all = zeros(algo.N, 1);
    
    % Extract data from fit_pop
    for k = 1:algo.N
        s = fit_pop{18,17,k};  % Access the struct
        F1_all(k) = s.F1;
        F2_all(k) = s.F2;
        rank_all(k) = s.rank;
    end
    
    % Create figure
    fig = figure('Visible', 'off');  % Create figure without displaying it
    
    % Plot all solutions
    scatter(F1_all, F2_all, 20, rank_all, 'filled');
    colormap(jet);
    colorbar;
    xlabel('F1 (Congestion)');
    ylabel('F2 (Energy Consumption)');
    title(sprintf('Generation %d - Population Size %d - CP %.1f', generation, algo.N, algo.cp));
    grid on;
    
    % Highlight rank 1 (Pareto front)
    hold on;
    pareto_idx = find(rank_all == 1);
    scatter(F1_all(pareto_idx), F2_all(pareto_idx), 50, 'r', 'filled');
    hold off;
    
    % Save figure
    saveas(fig, sprintf('%s/gen_%04d.png', outputFolder, generation));
    close(fig);
end

function hypervolume = calculateHypervolume(generationData)
    % Calculate hypervolume indicator (approximation)
    % This is a simple approximation - for proper hypervolume you'd use specialized algorithms
    hypervolume = zeros(length(generationData), 1);
    
    % Define reference point (should be worse than any solution)
    refPoint = [1.2 * max([generationData.bestF1]), 1.2 * max([generationData.bestF2])];
    
    for g = 1:length(generationData)
        if ~isempty(generationData(g).paretoFront)
            area = 0;
            sortedFront = sortrows(generationData(g).paretoFront);
            
            % Approximate hypervolume using rectangular areas
            for i = 1:size(sortedFront, 1)
                if i == 1
                    width = sortedFront(i,1) - 0;
                else
                    width = sortedFront(i,1) - sortedFront(i-1,1);
                end
                
                if i == size(sortedFront, 1)
                    height = refPoint(2) - sortedFront(i,2);
                else
                    height = sortedFront(i+1,2) - sortedFront(i,2);
                end
                
                area = area + (width * height);
            end
            hypervolume(g) = area;
        end
    end
end

function generateSummaryPlots(results, outputFolder)
    % Generate summary plots for the experiment
    
    % Extract generation numbers and hypervolume values
    generations = [results.generationData.generation];
    hypervolumes = results.hypervolume;
    
    % Hypervolume over generations
    fig1 = figure('Visible', 'off');
    builtin('plot', generations, hypervolumes, '-o', 'LineWidth', 2);
    xlabel('Generation');
    ylabel('Hypervolume');
    title(sprintf('Hypervolume Progress (Pop=%d, CP=%.1f)', results.populationSize, results.crossoverProb));
    grid on;
    saveas(fig1, sprintf('%s/hypervolume_progress.png', outputFolder));
    close(fig1);
    
    % Final Pareto front
    if ~isempty(results.finalParetoFront)
        fig2 = figure('Visible', 'off');
        F1_values = [results.finalParetoFront.F1];
        F2_values = [results.finalParetoFront.F2];
        scatter(F1_values, F2_values, 50, 'filled');
        xlabel('F1 (Congestion)');
        ylabel('F2 (Energy Consumption)');
        title(sprintf('Final Pareto Front (Pop=%d, CP=%.1f)', results.populationSize, results.crossoverProb));
        grid on;
        saveas(fig2, sprintf('%s/final_pareto_front.png', outputFolder));
        close(fig2);
    end
end


%%Initialize

    %%Random Initialize
    
    
    
   
    %%Evaulate

%%Itirations
    %%Selection

    %%Variation

    %%Evaulation

    %%Survivor

function [pop] = randomPopulation()
    global var;
    global schedule;
    global algo;

    pop = zeros(18, 2, algo.N);
    for i = 1:algo.N    
        for row = 1:18
            pop(row,1,i) = algo.lbv + (algo.ubv-algo.lbv) * rand();
            pop(row,2,i) = algo.lbT + (algo.ubT-algo.lbT) * rand();
        end
        
    end
end

function [fit_pop] = evaluate(pop)
    global var;
    global schedule;
    global algo;
    
    algoN = size(pop,3);
    fit_pop = cell(18, 17, algoN);

    for i = 1:algoN
        fitness = 0;
        fitness2 = 0;
        for row = 1:18
            for col = 1:17
                fit_pop{row,col,i} = schedule;
                fit_pop{row,col,i}.v = pop(row,1,i);
                fit_pop{row,col,i}.T = round(pop(row,2,i));
                fit_pop{row,col,i}.number = i;

                fit_pop{row,col,i}.f1 = (var.d(col) * var.P(row)) / (fit_pop{row,col,i}.T * fit_pop{row,col,i}.v * var.C);
                
               
                fit_pop{row,col,i}.f2 = fit_pop{row,col,i}.T * (fit_pop{row,col,i}.v ^ 2);
                fitness = fitness + fit_pop{row,col,i}.f1;
                fitness2 = fitness2 + fit_pop{row,col,i}.f2;
                if row == 18 && col == 17
                    fit_pop{row,col,i}.F2 = fitness2;
                    fit_pop{row,col,i}.F1 = fitness;
                end

                
            end
        end
         
         
    end

    
    %%we have the pop with fitness, now find rank and dist of the struct
    sortedRank = {};
    rankCounter = 1;
    nIndex = 1:algoN;
    minF1 = 999999;
    maxF1 = -1;
    minF2 = 999999;
    maxF2 = -1;

   while ~isempty(nIndex)
        front = [];
        for i = 1:length(nIndex)
            index_i = nIndex(i);
            dominated = false;

            if fit_pop{18,17,index_i}.F1 < minF1
                minF1 = fit_pop{18,17,index_i}.F1;
            end
            if fit_pop{18,17,index_i}.F1 > maxF1
                maxF1 = fit_pop{18,17,index_i}.F1;
            end
            if fit_pop{18,17,index_i}.F2 < minF2
                minF2 = fit_pop{18,17,index_i}.F2;
            end
            if fit_pop{18,17,index_i}.F2 > maxF2
                maxF2 = fit_pop{18,17,index_i}.F2;
            end



            for j = 1:length(nIndex)
                index_j = nIndex(j);
                if i ~= j
                    if  (fit_pop{18,17,index_j}.F1 <= fit_pop{18,17,index_i}.F1) && ...
                        (fit_pop{18,17,index_j}.F2 <= fit_pop{18,17,index_i}.F2) && ...
                       ((fit_pop{18,17,index_j}.F1 < fit_pop{18,17,index_i}.F1) || ...
                        (fit_pop{18,17,index_j}.F2 < fit_pop{18,17,index_i}.F2))
                        dominated = true;
                        break;
                    end
                end
                
            end
            if ~dominated
                front = [front, index_i];

                fit_pop{18,17,index_i}.rank = rankCounter; %%%%%%

                %%fit_pop_copy %%remove fit_pop{:,:,i}
            end
        end
        sortedRank{end+1} = front;
        rankCounter = rankCounter + 1;
        nIndex = setdiff(nIndex, front);%%this removes front people from size and then we get the new size

   end
   %%disp(rankCounter);
   %%disp(fit_pop{18,17,423});
   %%disp(sortedRank);
   %%disp(length(sortedRank));

   for i = 1:length(sortedRank) %each i is one front
           sortedF1 = {};
           sortedF2 = {};
       for j = 1:length(sortedRank{i})
           indv = sortedRank{i}(j);
           fit_pop{18,17,indv}.distance = 0;
           sortedF1{end+1} = fit_pop{18,17,indv};
           sortedF2{end+1} = fit_pop{18,17,indv};
           
       end
       
       % Sort F1
        F1_values = zeros(1, length(sortedF1));
     
        for k = 1:length(sortedF1)
            F1_values(k) = sortedF1{k}.F1; % Access F1 from each element
        end
        
        [~, sorted_indices] = sort(F1_values); % Ascending order (default)
        
        sortedF1 = sortedF1(sorted_indices);
       
        % Sort F2
        F2_values = zeros(1, length(sortedF2));
        for k = 1:length(sortedF2)
            F2_values(k) = sortedF2{k}.F2; % Access F1 from each element
        end
        
        [~, sorted_indices] = sort(F2_values); % Ascending order (default)
        
        sortedF2 = sortedF2(sorted_indices);
       
        %%they are sorted yippie
        fit_pop{18,17,sortedF1{1,1}.number}.distance = 99999; %%first element of the rank is big number

        fit_pop{18,17,sortedF1{1,length(sortedF1)}.number}.distance = 99999; %%last element of the rank is big number


        fit_pop{18,17,sortedF2{1,1}.number}.distance = 99999; %%first element of the rank is big number

        fit_pop{18,17,sortedF2{1,length(sortedF2)}.number}.distance = 99999; %%last element of the rank is big number

        for j = 2:length(sortedF1)-1
            cd1 = sortedF1{1,j}.distance + ((sortedF1{1,j+1}.F1 - sortedF1{1,j-1}.F1)/(maxF1 - minF1));%crowding distance
            cd2 = sortedF2{1,j}.distance + ((sortedF2{1,j+1}.F2 - sortedF2{1,j-1}.F2)/(maxF2 - minF2));%crowding distance
            sortedF1{1,j}.distance = cd1+cd2;
            fit_pop{18,17,sortedF1{1,j}.number}.distance = cd1+cd2;
        end
   end
   for k = 1:algoN
       if fit_pop{18,17,k}.rank == rankCounter-1
        %disp(fit_pop{18,17,k})  % Use curly braces to access struct
       end
   end
end

function [select_pop] = selection(fit_pop)
    global var;
    global schedule;
    global algo;

    select_pop = {};
    
    for i = 1:algo.N
        randomNumber1 = randi([1, algo.N]);
        randomNumber2 = randi([1, algo.N]);
        while randomNumber2 == randomNumber1 %%idk i dont wanna choose the same number
            randomNumber2 = randi([1, algo.N]);
        end

        if (fit_pop{18,17,randomNumber1}.rank < fit_pop{18,17,randomNumber2}.rank) || ((fit_pop{18,17,randomNumber1}.rank == fit_pop{18,17,randomNumber2}.rank) && (fit_pop{18,17,randomNumber1}.distance > fit_pop{18,17,randomNumber2}.distance))
            select_pop{end+1} = fit_pop(:,:,randomNumber1);
        else
            select_pop{end+1} = fit_pop(:,:,randomNumber2);
        end
    end
end

function [double_pop] = variation(select_pop, fit_pop)
    global var;
    global schedule;
    global algo;
    
    var_pop = {};
    current_gen = algo.current_gen;
    if algo.adaptive
        algo.mc = algo.initial_mc * (1 - 0.5 * (current_gen / algo.generations));
    end
    select_pop_clone = select_pop;
    parent_pop = {};
    while ~isempty(select_pop_clone)
   
        %%disp(size(select_pop_clone, 2));
        if size(select_pop_clone, 2) == 1
        % Option 2: Add the last individual as a single-parent pair
            parent_pop{end+1} = {select_pop_clone(:,1)};
            break;
        end
        
        randomParent1 = randi([1, size(select_pop_clone, 2)]);
        parent1 = select_pop_clone(:,randomParent1);
        select_pop_clone(:,randomParent1) = [];  % Remove selected parent

        
        randomParent2 = randi([1, size(select_pop_clone, 2)]);
        parent2 = select_pop_clone(:,randomParent2);
        select_pop_clone(:,randomParent2) = [];  % Remove selected parent

        parent_pop{end+1} = {parent1, parent2};
    end
    
    %%SBX TIME


    %this should be in a loop for each T or v basically
    
    for i = 1 : size(parent_pop,2) %loop of each pair
        %%this is in a loop for each pair
        sizeO = size(parent_pop{1,1}{1,1}{1,1},1);
        o1 = cell(sizeO,1);
        o2 = cell(sizeO,1);
        
         for g = 1:sizeO
            o1{g} = schedule;
            o2{g} = schedule;
        end

        for j = 1:sizeO
            if rand() < algo.cp
                k = rand();
                k2 =rand();
                beta = 0;
                beta2 = 0;
                if k <= 0.5
                    beta = (2*k)^(1/(algo.nc + 1));
                else
                    beta = (1/2*(1-k)) ^ (1/(algo.nc + 1));
                end
                if k2 <= 0.5
                    beta2 = (2*k)^(1/(algo.nc + 1));
                else
                    beta2 = (1/2*(1-k)) ^ (1/(algo.nc + 1));
                end
        
                p1v = parent_pop{1,i}{1,1}{1,1}{j,1}.v;
                p2v = parent_pop{1,i}{1,2}{1,1}{j,1}.v;
    
                p1T = parent_pop{1,i}{1,1}{1,1}{j,1}.T;
                p2T = parent_pop{1,i}{1,2}{1,1}{j,1}.T;
    
                %disp(p1v);
                %disp(p2v);
                %disp(p1T);
                %disp(p2T);
    
                off_v1 = 0.5 * ((p1v+p2v) - beta*(p2v-p1v));
                off_v2 = 0.5 * ((p1v+p2v) + beta*(p2v-p1v));
    
                off_T1 = 0.5 * ((p1T+p2T) - beta2*(p2T-p1T));
                off_T2 = 0.5 * ((p1T+p2T) + beta2*(p2T-p1T));
    
                %bound chek tume
    
                off_v1 = max((min(off_v1, algo.ubv)),algo.lbv);
                off_v2 = max((min(off_v2, algo.ubv)),algo.lbv);
    
                off_T1 = max((min(off_T1, algo.ubT)),algo.lbT);
                off_T2 = max((min(off_T2, algo.ubT)),algo.lbT);
    
                o1{j}.v = off_v1;
                o1{j}.T = round(off_T1);
    
                o2{j}.v = off_v2;
                o2{j}.T = round(off_T2);
            else
                o1{j}.v = parent_pop{1,i}{1,1}{1,1}{j,1}.v;
                o1{j}.T = round(parent_pop{1,i}{1,1}{1,1}{j,1}.T);
    
                o2{j}.v = parent_pop{1,i}{1,2}{1,1}{j,1}.v;
                o2{j}.T = round(parent_pop{1,i}{1,2}{1,1}{j,1}.T);
            end
            
            
        end
        offsprings = [o1; o2];

        
        %mutate the children
        for j = 1:size(offsprings,1)
            ind1 = cell(1,1);
            ind2 = cell(1,1);
            if rand() < algo.mc %mutate
                ri = rand();
                bi = 0;
                y = 0;
                
                if ri < 0.5 
                    bi = (2*ri)^(1/(algo.nm+1))-1;
                else
                    bi = 1 - (2* (1-ri)^(1/(algo.nm+1)));
                end

                y1 = offsprings{j,1}.v + (algo.ubv - algo.lbv)*bi;
                y2 = offsprings{j,1}.T + (algo.ubT - algo.lbT)*bi;

                y1 = max((min(y1, algo.ubv)),algo.lbv);
                y2 = max((min(y2, algo.ubT)),algo.lbT);

                offsprings{j,1}.v = y1;
                offsprings{j,1}.T = round(y2);

                %%ok so i will make this so that it is 18x17 

                n = length(offsprings);
                n = floor(n/2);
                mat1 = offsprings(1:n);
                mat2 = offsprings(n+1:end);

                off_mat1 = {};
                off_mat2 = {};

                for l = 1:var.sized
                    off_mat1 = [off_mat1, mat1];
                    off_mat2 = [off_mat2, mat2];
                end

                ind1 = {off_mat1};
                ind2 = {off_mat2};
            
            else
                n = length(offsprings);
                n = floor(n/2);
                mat1 = offsprings(1:n);
                mat2 = offsprings(n+1:end);

                off_mat1 = {};
                off_mat2 = {};

                for l = 1:var.sized
                    off_mat1 = [off_mat1, mat1];
                    off_mat2 = [off_mat2, mat2];
                end

                ind1 = {off_mat1};
                ind2 = {off_mat2};
            end  
        end
        
        var_pop = [var_pop ; ind1];
        var_pop = [var_pop ; ind2];
    end
        %%merge var pop and fit pop and it should be 18x2x1000

        double_pop = zeros(18, 2, algo.N*2);
        for i = 1:algo.N*2   
            for row = 1:18
                if i <= algo.N
                    %disp(class(var_pop{i}));
                    double_pop(row,1,i) = var_pop{i}{row}.v;%%speed v
                    double_pop(row,2,i) = round(var_pop{i}{row}.T);%%Train num T
                else
                    double_pop(row,1,i) = fit_pop{row,1,i-algo.N}.v;%%speed v
                    double_pop(row,2,i) = round(fit_pop{row,1,i-algo.N}.T);%%Train num T
                end

            end
            
        end
        
end
    

function [sur_pop] = survivor(joe_pop)
    global var;
    global schedule;
    global algo;

    sur_pop = cell(18,17,algo.N);
    %sort joe according to rank
    joe_size = size(joe_pop,3);
    ranks = zeros(joe_size,1);
    for i = 1:joe_size
        ranks(i) = joe_pop{18,17,i}.rank;
    end

    [~, sorted_indices] = sort(ranks);  % Change to 'descend' if needed
    joe_rankSorted = joe_pop(:, :, sorted_indices);

    %for k = 1:1000
        
     %       disp(joe_rankSorted{18,17,k})  % Use curly braces to access struct
        
    %end

    joe_size = joe_size / 2;
    %we want half of the population
    last_rank = joe_rankSorted{18,17,joe_size}.rank;
    counter = 0;
    extra = 0;
   
    for i = 1: joe_size*2
        if joe_rankSorted{18,17,i}.rank < last_rank
            for row = 1:18
                for col = 1:17
                    sur_pop{row,col,i} = schedule;
                    sur_pop{row,col,i}.v = joe_rankSorted{row,col,i}.v;
                    sur_pop{row,col,i}.T = round(joe_rankSorted{row,col,i}.T);
                    sur_pop{row,col,i}.f1 = joe_rankSorted{row,col,i}.f1;
                    sur_pop{row,col,i}.f2 = joe_rankSorted{row,col,i}.f2;
                    sur_pop{row,col,i}.F1 = joe_rankSorted{row,col,i}.F1;
                    sur_pop{row,col,i}.F2 = joe_rankSorted{row,col,i}.F2;
                    sur_pop{row,col,i}.distance = joe_rankSorted{18,17,i}.distance;
                    sur_pop{row,col,i}.rank = joe_rankSorted{18,17,i}.rank;
                    sur_pop{row,col,i}.number = joe_rankSorted{18,17,i}.number;
                end
            end

        elseif joe_rankSorted{18,17,i}.rank == last_rank
            counter = counter + 1;
        end
        if joe_rankSorted{18,17,i}.rank > last_rank
            extra = i;
            break;
        end
    end
    ball = extra - counter;
    %disp(extra - counter);
    %disp(joe_rankSorted{18,17,extra}.rank); %supposedly last element of last front
    %disp(joe_rankSorted{18,17,extra-1}.rank);%last element of the last front
    %disp(joe_rankSorted{18,17,extra+1}.rank); %bigger

    %disp(joe_rankSorted{18,17,ball}.rank); %first element of the last front
    %disp(joe_rankSorted{18,17,ball-1}.rank);
    %disp(joe_rankSorted{18,17,ball+1}.rank);

    last_front = cell(18,17,counter);
    
    inx = 0;
    for i = ball:extra-1
        inx = inx + 1;
        for col = 1:18
            for row = 1:17
                last_front{col,row,inx} = schedule;
                last_front{col,row,inx}.v = joe_rankSorted{col,row,i}.v;
                last_front{col,row,inx}.T = round(joe_rankSorted{col,row,i}.T);
                last_front{col,row,inx}.f1 = joe_rankSorted{col,row,i}.f1;
                last_front{col,row,inx}.f2 = joe_rankSorted{col,row,i}.f2;
                last_front{col,row,inx}.F1 = joe_rankSorted{18,17,i}.F1;
                last_front{col,row,inx}.F2 = joe_rankSorted{18,17,i}.F2;
                last_front{col,row,inx}.rank = joe_rankSorted{18,17,i}.rank;
                last_front{col,row,inx}.distance = joe_rankSorted{18,17,i}.distance;
                last_front{col,row,inx}.number = joe_rankSorted{18,17,i}.number;
            end
        end
    end

    % Extract distances for all elements in last_front
    distances = zeros(counter, 1);  % Preallocate for speed
    for i = 1:counter;
        distances(i) = last_front{18,17,i}.distance;  % Assuming distance is the same for all (col,row) in slice i
    end
    
    % Sort indices in descending order of distance
    [~, sorted_indices] = sort(distances, 'descend');
    
    % Reorder last_front based on sorted distances
    last_front_sorted = cell(18, 17, counter);
    for new_pos = 1:counter
        original_pos = sorted_indices(new_pos);
        last_front_sorted(:, :, new_pos) = last_front(:, :, original_pos);
    end
    
    

    grab = algo.N - ball+1;

    for i = 1:grab
        balls = ball+i-1;
        for row = 1:18
            for col = 1:17
                sur_pop{row,col,balls} = schedule;
                sur_pop{row,col,balls}.v = last_front_sorted{row,col,i}.v;
                sur_pop{row,col,balls}.T = round(last_front_sorted{row,col,i}.T);
                sur_pop{row,col,balls}.f1 = last_front_sorted{row,col,i}.f1;
                sur_pop{row,col,balls}.f2 = last_front_sorted{row,col,i}.f2;
                sur_pop{row,col,balls}.F1 = last_front_sorted{18,17,i}.F1;
                sur_pop{row,col,balls}.F2 = last_front_sorted{18,17,i}.F2;
                sur_pop{row,col,balls}.distance = last_front_sorted{18,17,i}.distance;
                sur_pop{row,col,balls}.rank = last_front_sorted{18,17,i}.rank;
                sur_pop{row,col,balls}.number = last_front_sorted{18,17,i}.number;

            end
        end
        
    end
end


function plotBob(fit_pop)
    global algo;
    
    % Initialize arrays to collect data
    F1_all = zeros(algo.N, 1);
    F2_all = zeros(algo.N, 1);
    rank_all = zeros(algo.N, 1);
    f1_all = zeros(algo.N, 1);
    f2_all = zeros(algo.N, 1);
    T_all = zeros(algo.N, 1);
    v_all = zeros(algo.N, 1);
    number_all = zeros(algo.N, 1);
    
    % Extract data from fit_pop
    for k = 1:algo.N
        s = fit_pop{18,17,k};  % Access the struct
        F1_all(k) = s.F1;
        F2_all(k) = s.F2;
        rank_all(k) = s.rank;
        f1_all(k) = s.f1;
        f2_all(k) = s.f2;
        T_all(k) = s.T;
        v_all(k) = s.v;
        number_all(k) = s.number;
    end
    
    % Create scatter plot
    fig = figure;
    scatter_handle = scatter(F1_all, F2_all, '.');
    xlabel('F1');
    ylabel('F2');
    title('F1 vs F2');
    grid on;
    
    % Enable data cursor mode
    dcm = datacursormode(fig);
    set(dcm, 'Enable', 'on');
    
    % Customize data tips
    dcm.UpdateFcn = @(obj, event) customDataTip(obj, event, rank_all, f1_all, f2_all, T_all, v_all, number_all);
end

% Custom function to format data tips
function output_txt = customDataTip(~, event, rank_all, f1_all, f2_all, T_all, v_all, number_all)
    idx = event.DataIndex;  % Index of the hovered point
    output_txt = {
        ['F1: ', num2str(event.Position(1))], ...
        ['F2: ', num2str(event.Position(2))], ...
        ['Rank: ', num2str(rank_all(idx))], ...
        ['f1: ', num2str(f1_all(idx))], ...
        ['f2: ', num2str(f2_all(idx))], ...
        ['T: ', num2str(T_all(idx))], ...
        ['v: ', num2str(v_all(idx))], ...
        ['Number: ', num2str(number_all(idx))]
    };
end