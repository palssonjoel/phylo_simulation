RStudio not running
Traceback:
15: (function (prestime, inf.time, ...) 
    {
        t = prestime - inf.time
        x <- list(...)
        do.call(pFunc, c(list(t = t), x))
    })(prestime = 220L, inf.time = 219L, t_incubation = 2.46557602474415)
14: do.call(pFunc_eval, c(list(prestime = prestime), parameters))
13: pasedFunction$vect(prestime = pres.time, .SD)
12: `[.data.table`(res$table.hosts, active.hosts, pasedFunction$vect(prestime = pres.time, 
        .SD), by = "hosts.ID", .SDcols = pasedFunction$vectArgs)
11: res$table.hosts[active.hosts, pasedFunction$vect(prestime = pres.time, 
        .SD), by = "hosts.ID", .SDcols = pasedFunction$vectArgs]
10: applyFunctionToHosts(res, pres.time, pasedFunction, active.hosts)
9: getExitingMoving(res$host.info.A, pres.time, pExitParsed)
8: singleDiscrete(...)
7: nosoiSim(type = "single", popStructure = "discrete", length.sim = sim_length, 
       max.infected = max_infections, init.individuals = 1, init.structure = "Denmark", 
       structure.matrix = transition_matrix, pExit = p_exit_func, 
       param.pExit = list(t_incubation = t_incub_func), timeDep.pExit = FALSE, 
       diff.pExit = FALSE, pMove = p_move_func, param.pMove = NA, 
       timeDep.pMove = FALSE, diff.pMove = FALSE, nContact = n_contact_func, 
       param.nContact = NA, timeDep.nContact = FALSE, diff.nContact = FALSE, 
       pTrans = p_trans_density2, param.pTrans = list(p_max = p_max_func, 
           t_incubation = t_incub_func), timeDep.pTrans = TRUE, 
       diff.pTrans = TRUE, hostCount.pTrans = TRUE, prefix.host = "H", 
       print.progress = TRUE, print.step = 10)
6: run_nosoi(transition_matrix, max_infections = max_infections, 
       sim_length = sim_length, out_dir = simulation_dir)
5: doTryCatch(return(expr), name, parentenv, handler)
4: tryCatchOne(expr, names, parentenv, handlers[[1L]])
3: tryCatchList(expr, classes, parentenv, handlers)
2: tryCatch({
       run_nosoi(transition_matrix, max_infections = max_infections, 
           sim_length = sim_length, out_dir = simulation_dir)
   }, error = function(e) {
       msg <- paste0("Attempt ", attempts, " failed with error: ", 
           conditionMessage(e))
       log_print(msg)
       return(NULL)
   })
1: run_simulation(max_infections = max_infections, sim_length = sim_length, 
       run_no = run_no, out_dir = out_dir)

