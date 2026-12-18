# DD badgers updated timestep functions
# Written by JC 3/12/2026


## Projection layout
# Count f/m yearlings, f/m adults, pregnant females - store in vec
# Track moves
# Reproduction - pregnant females produce clutches, cub survive and stored in vec
# Survival of yearlings and adults, but no stage transition
# Culls, cubs able to be culled?
# Preganacy (delayed implantation) - DD step with ricker function. Store pregnant fem number for next year
# Age up and fill in outputs


# updated dmat creation, which accomodates pregnant females
# DD dispersal probability matrix ----
# social groups range 1 - 27, not observed larger than this,
# Dispersal prob calculated with logistic between 0 - 0.3, 
# Dispersal equal for males and females in each patch - should vary with sex and stage
ddDmat_IBM <- function(survey_stages = c("Yealring_f", "Yealring_m", "Adult_f", "pAdult_f", "Adult_m"),   # has to include pregnant fems
                   dispersal_stages, 
                   npatches, 
                   group_size) {    # what is the carrying capacity (can be vector (k per patch))
  
  # getting the index of each stage - to check 
  I_Af <- which(survey_stages=="Adult_f")
  I_pAf <- which(survey_stages=="Preg_Adult_f")   # include pregnant adults
  I_Am <- which(survey_stages=="Adult_m")
  I_Yf <- which(survey_stages=="Yearling_f")
  I_Ym <- which(survey_stages=="Yearling_m")
  
  if (is.null(I_Af) | is.null(I_pAf) | is.null(I_Am) | is.null(I_Yf) | is.null(I_Ym)){
    stop("survey_stages must include the following  stages, in any order: 
         'Yearling_f', 'Adult_f', 'Preg_Adult_f', Yearling_m' and 'Adult_m'")
  }
  
  if(length(group_size) != npatches){
    stop("You must provided the sizes for each group")
  }
  
  I_leavers <- which(survey_stages %in% dispersal_stages)
  
  Dmat <- matrix(0, ncol = length(survey_stages), nrow = npatches) # row = number patches
  colnames(Dmat) <- survey_stages
  
  max_move <- 0.3  # greatest proportion of moving individuals
  xhalf <- 15
  steepness = 0.5
  for (p in 1:npatches){
    p_move<- round(max_move/(1+exp(-steepness*(group_size-xhalf))), 3)       
    
    p_move[p_move<0] <- 0   # setting any negatives to 0
    p_move[p_move >1] <- 1
    Dmat[p,I_leavers] <- p_move[p]   # equal for all indivs or variable between sexes? vary K value for males and females?
  }
  
  return(Dmat)
} 



updated_proj_meta_DDdisp_norem_IBM <- function(Umat,
                                     initial,
                                     stagedist,  # proportion of each stage (no longer used - individuals are sampled)
                                     params,
                                     stagenames = c("Yearling_f", "Adult_f"  , "Yearling_m" ,"Adult_m" ),  
                                     npatches,
                                     time,
                                     max_group = 28,
                                     survey_stages = c("Yearling_f", "Adult_f", "Yearling_m", "Adult_m", "pAdult_f"),
                                     dispersal_stages = c("Adult_f", "Adult_m", "pAdult_f"),
                                     return.vec= TRUE){
  # input checks
  if (time <= 1) {stop("Time must be a positive integer")
  } else {time <- as.integer(time)}
  
  if (is.null(initial)) {
    stop("You must provide initial population vector with each stage abundance")
  } else {n0 <- as.numeric(initial)}
  
  if(is.null(stagenames) || length(stagenames) == 0) {
    stop("stagenames must be provided for correct matrix dimensions")
  }
  
  if (is.null(params)) {
    stop("Please provide parameters for selected density-dependent function")
  }
  
  # Check that the n_stages*n_patches = n_col of Umat:
  nStages<- length(stagenames)
  if (ncol(Umat)!=nStages*npatches){
    stop("Umat dimensions do not match the number of stages multiplied by the 
         number of patches.")
  }
  
  # Check that they used "Adult_f" and "Adult_m" in the stage names, since we
  # use a mating function that looks for those.
  I_Af <- which(survey_stages=="Adult_f")
  I_Am <- which(survey_stages=="Adult_m")
  I_Yf <- which(survey_stages=="Yearling_f")
  I_Ym <- which(survey_stages=="Yearling_m")
  I_pAf <- which(survey_stages=="pAdult_f")
  if (is.null(I_Af) | is.null(I_Am) | is.null(I_Yf) | is.null(I_Ym)){
    stop("To use the mating function and density dependence, the function call 
         expects the stagenames to include the following four stages, in any order: 
         'Yearling_f', 'Adult_f', 'Yearling_m' and 'Adult_m'")
  } ####CH: you may want to update this check, if the pregnant adults must be included!
  
  # Check that the stages identified as dispersers are found in the stages surveyed at start of timestep:
  I_leavers<- which(survey_stages %in% dispersal_stages)    
  if (length(I_leavers)!= length(dispersal_stages)){
    stop("Check names of dispersal stages - the number of stages identified 
         as dispersers does not match the number of dispersal stages specified.")
  }
  
  # Set up  output
  Vec <- matrix(0, ncol = length(stagenames)*npatches, nrow = time + 1)  # matrix to fill with stage abundance.  row= time, col= stage
  Pop <- numeric(length= (time + 1))       # vector to fill with total pop size each year
  Group <- matrix(0, ncol = npatches, nrow = time+1)   # group sizes each year
  Leavers <- matrix(0, ncol = length(survey_stages)*npatches, nrow = time)   # matrix to fill with the number of individuals leaving each patch each year (by each stage)
  
  colnames(Vec) <- rep(stagenames, npatches)  # naming columns of matrix as stages 
  rownames(Vec) <- 0:(time)   # rows correspond to each year of projection. Row 0 = initial or n0
  Vec[1, ] <- floor(n0)     # makes sure this is as an integer, no decimals  
  Pop[1] <- as.numeric(sum(n0))
  
  for (p in 1:npatches){
    x <- (1 +4*(p-1)) : (4*p)   # boundaries containing each patch abundances
    Group[1,p] <- sum(Vec[1, x])     # filling first row of group matrix
  }
  
  # Loop = density dependent matrix application for each year and patch
  for (i in 1:time) {   #  projection until end time
    sizes <- vector()     # group sizes this year
    for (p in 1:npatches){
      sizes[p] <- sum(Vec[i , (1+4*(p-1)):(4*p)])   # sum every 4 entries
    }
    
    # initial survey 
    # getting index positions for each stage - order yf, af, ym, am
    yearlingfems <- seq(from=I_Yf, by=length(stagenames), to=length(stagenames)*npatches)   # indexing assumes length(stages) = 4 
    adultfems <- seq(from=I_Af, by=length(stagenames), to=length(stagenames)*npatches)
    yearlingmales<- seq(from=I_Ym, by=length(stagenames), to=length(stagenames)*npatches)
    adultmales<- seq(from=I_Am, by=length(stagenames), to=length(stagenames)*npatches)
    
    # filling in adbunance per group
    thisYearlingfems <- Vec[i, yearlingfems]
    thisYearlingmales <- Vec[i, yearlingmales]
    thisAdultmales <- Vec[i, adultmales]
    
    totalAdultfems <- Vec[i, adultfems]   # total adult females both pregnant and not
    
    if(i == 1){   # first year of projection, we need to assign pregnant females)
    thisPregnantfems <- round(0.25 * totalAdultfems)    # how many of total are pregnant? 
                                                     ### For now use 25%,but Check rogers 1997 (and analysis script) for DD prop reproducing
    } else(thisPregnantfems <- new_pregfems)  # subsequent years, we use the number of pregnant females from last year
    thisAdultfems <- totalAdultfems - thisPregnantfems   # remaining adult females are not pregnant
    
    survey_vec <- vector(length = npatches * length(survey_stages))   # this survey vector includes 5 'stages' (pregnant = 5)
  
    v <- c(thisYearlingfems, thisAdultfems,thisYearlingmales, thisAdultmales, thisPregnantfems)     # yf, ym, af, am, paf in 5th position # 
    survey_mat <- matrix(v, nrow = npatches, ncol = length(survey_stages), byrow = FALSE)    # each row is stage abundance per patch
    colnames(survey_mat) <- survey_stages
    survey_vec <- as.vector(t(survey_mat))
   
    ## dispersal process: UPDATED DDmat creation counts pregnant females in movers
    prob_leaving <- ddDmat_IBM(survey_stages, # names of all stages
                               dispersal_stages, # names of only dispersing stages
                               npatches, # number of patches
                               group_size = sizes)
    # reshape prob_leaving into a vector with stages within patches:
    prob_leaving<- as.vector(t(prob_leaving))
    
    # individuals leaving patches
    leavers <- rbinom(n = length(survey_vec),       # how many observations
                      size = survey_vec,            # how many trials
                      prob = prob_leaving)
    
    #### Arrival process: which leavers arrive where
    prob_arrival <- ddHmat(survey_stages,
                           dispersal_stages,
                           npatches,
                           group_size = sizes,                 # current size of every group
                           max_group,                  # carrying capacity (single value or vector)
                           steepness = 0.2)
    
    prob_arriving <- as.vector(t(prob_arrival))
    
    # individuals arriving to patches
    arrivers <- matrix(0, nrow=npatches, ncol=length(survey_stages))   # individuals arriving in other patches length = 5 - work in vec instead of matrix
    for (p in 1:npatches){
      Ipatch <- (1+5*(p-1)):(5*p) # indices of the patch rows/cols in Vec and Umat - updated to include 5 entries
      subleavers<- leavers[Ipatch]
      if (sum(subleavers)<1){ next }   # only continues if there are individuals leaving current patch
      # possible destinations
      arrival_patches <- setdiff(1:npatches, p)   # setdiff compares differences between dataframes, removes p from all other patches
      # destinations for the number of individuals (currently, we sum all individuals leaving a given location. 
      # Would need to update if probability of arrival was stage-specific)
      subarrivers<- matrix(0, nrow=npatches, ncol=length(survey_stages))
      for (s in I_leavers){
        destinations<- sample(x = arrival_patches, 
                              size = subleavers[s],
                              replace = TRUE,
                              prob = prob_arrival[arrival_patches,s])  # changing index for correct number of probabilities
        
        subarrivers[,s]<- tabulate(destinations, nbins = npatches)
      }
      arrivers <- arrivers + subarrivers     # CHECK that this does not duplicate with loop?
    }
    # change arrivers into a row vector with stages within patches:
    arrivers<- as.vector(t(arrivers))
    
    # Check that the number of leavers is equal to the number of arrivers.
    if (sum(leavers) != sum(arrivers)){
      stop('Code bug: the number of leavers does not equal the number of arrivers during dispersal step.')
    }
    
    postdispVec<- survey_vec - leavers + arrivers      # number of individuals per patch after moving
    Leavers[i,] <- leavers # assigning leavers vec to relevant row in Leavers matrix
    
    # Next, individuals reproduce in their new patches:
    births<- rep(0, length(postdispVec))  # if this was shortened to same length as Vec, could sum births easier at end
    for (p in 1:npatches){
      Ipatch<- (1+5*(p-1)):(5*p) # indices of the patch rows/cols in Vec and Umat
      
      # Nf calculation
      subNf <- sum(postdispVec[Ipatch[I_Af]], postdispVec[Ipatch[I_Yf]], postdispVec[Ipatch[I_pAf]])    # Nf sums yearling and all adult fems in Vec matrix
      subNm <- sum(postdispVec[Ipatch[I_Am]], postdispVec[Ipatch[I_Ym]])   # Nm 
      
      # ricker density dependence
      subN <- sum(postdispVec[Ipatch])  # pop sizes sums row i for cols corresponding to patch p
      repro <- badger_repro_IBM(params, subN #, subNf, subNm  # no longer need Nf and Nm
      )
      # Each pregnant female has a Poisson-distributed clutch size with mean size equal to repro:
      subbirths<- rpois(postdispVec[Ipatch[I_pAf]], repro)   # repro value includes ricker funtion, clutch size and cub survival 
      # Those offspring are female with binomial probability 0.5:
      female_births<- rbinom(n=1, size=sum(subbirths), prob= 0.5)
      male_births<- sum(subbirths) - female_births       # any non-female births assigned male 
      
      births[Ipatch[I_Yf]]<- female_births   # births at start of year that survive until yearling age at the start of year i+1
      births[Ipatch[I_Ym]]<- male_births
      ####CH: No, these births should be a hidden cub stage. They should not be 
      # counted as yearlings that get moved up to the adult stage at the end of the year.
    }
    
    # FROM HERE, WE CHANGE FROM 5 STAGES TO 4
    # no longer need to count pregnant fems separate after births
    postbirthVec <- vector(length = ncol(Vec))   
    
    for(p in 1:npatches){
      # 2 seperate indexing styles needed - with 4 or 5 stages
      disp_Ipatch<- (1+5*(p-1)):(5*p) # indices of the patch rows/cols in postdispVec
      birth_Ipatch<- (1+4*(p-1)):(4*p) # indices of the patch rows/cols in Vec and Umat
      
      postbirthVec[birth_Ipatch[I_Yf]] <- postdispVec[disp_Ipatch[I_Yf]]
      postbirthVec[birth_Ipatch[I_Ym]] <- postdispVec[disp_Ipatch[I_Ym]]
      ####CH: No, these births should be a hidden cub stage. They should not be 
      # counted as yearlings that get moved up to the adult stage at the end of the year.
      postbirthVec[birth_Ipatch[I_Am]] <- postdispVec[disp_Ipatch[I_Am]]
      postbirthVec[birth_Ipatch[I_Af]] <- postdispVec[disp_Ipatch[I_Af]] + postdispVec[disp_Ipatch[I_pAf]]  # combining pregnant into adult fem group
    }
  
    # Next, we apply survival to the postbirthVec - no stage transitions happen yet
    prob_surv<- colSums(Umat) # survival probabilities for all stages/patches, round? 
    ### Note that the input params could be updated to be a survival probability vector instead of a matrix
    
    postsurvVec <- rbinom(n = length(postbirthVec),      
                         size = postbirthVec,
                         prob = prob_surv)
    
    
    ### CULLS WOULD HAPPEN HERE
    # using post surv vec with 4 stages (original structure w/o preg fems)
    # remove individuals from survival vec, still storing births from start of year
    
    
    # DD pregnancy
    # some females will then become pregnant for next year, based on density dependence and mating function
    preg_prob <- rnorm(npatches, mean = 0.3, sd = 0.05)      # new function to calculate proportion of females likely to become pregnant based of THIS patch density
                      # shpuld vary between 0.2-0.4 - temp solution 
    new_pregfems <- rbinom(n = length(postsurvVec[adultfems]), 
                           size = postsurvVec[adultfems],    # sample from all surviving females
                           prob = preg_prob)   
    
    # when yearlings survive, they become adults. Adults that survive stay in their class
    postsurvVec[adultfems]<- postsurvVec[adultfems] + postsurvVec[yearlingfems]
    postsurvVec[adultmales]<- postsurvVec[adultmales] + postsurvVec[yearlingmales]
    
    # removing yearling entries (they are now adults)
    postsurvVec[yearlingfems] <- 0
    postsurvVec[yearlingmales] <- 0
    ####CH: After the survival is applied and the stages get advanced by 1, the 
    # (hidden) cubs should get moved up to be yearlings.
    
    for(p in 1:npatches){   
    postsurvVec[((1+4*(p-1)):(4*p))[I_Yf]] <- births[((1+5*(p-1)):(5*p))[I_Yf]]
    postsurvVec[((1+4*(p-1)):(4*p))[I_Ym]] <- births[((1+5*(p-1)):(5*p))[I_Ym]]   # cubs that survive this year become yearlings
    }
    ####CH: I'm a bit confused here. Didn't these births already get assigned to
    # the yearling classes back up at line 259-260?
    
    # Finally, we add the postsurvival vector to get next year's counts:
    Vec[(i+1),] <- postsurvVec    # combining yearling and adult survival with surviving cubs born this year 
    
    # group sizes next year
    sizes <- vector()
    # sum every 4 entries
    for (p in 1:npatches){
      sizes[p] <- sum(Vec[(i + 1), (1+4*(p-1)):(4*p)])
    }
    
    # filling in group size this year
    Group[(i + 1),] <- sizes
    
    # pop sizes by year
    Pop[i + 1] <- sum(Vec[(i + 1), ])
    
    # if pop size <= 0, stop and return message with year
    if(Pop[i]<= 0 || is.na(Pop[i])) {
      warning(paste("Projection stopped at time step", i, "because pop size reached 0 or below"))
      break
    }
  }
  
  # output objects
  if (isTRUE(return.vec)) {
    out <- list(pop = vector(), 
                vec = matrix(), 
                group = matrix(),
                leavers = matrix()
    )
    
    out$pop <- Pop
    out$vec <- Vec 
    out$group <- Group
    out$leavers <- Leavers
    
    return(out)
  } else {
    return(Pop)
  }
}






# ## Including culls in timestep
# updated_proj_meta_DDdisp_rem_IBM <- function(Umat,
#                                                initial,
#                                                stagedist,  # proportion of each stage (no longer used - individuals are sampled)
#                                                params,
#                                                stagenames = c("Yearling_f", "Adult_f"  , "Yearling_m" ,"Adult_m" ),  
#                                                npatches,
#                                                time,
#                                                max_group = 28,
#                                                survey_stages = c("Yearling_f", "Adult_f", "Yearling_m", "Adult_m", "pAdult_f"),
#                                                dispersal_stages = c("Adult_f", "Adult_m", "pAdult_f"),
#                                                remyear = NULL,  # removal year = vector of years 
#                                                rem_strat = "random",  # not used
#                                                bias = NULL,           # not used
#                                                return.vec= TRUE, 
#                                                return.remvec = FALSE)