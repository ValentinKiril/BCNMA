library(tidyverse)
library(ggplot2)
library(LaplacesDemon)
library(boot)
library(rstan)
library(posterior)

model <- stan_model("Master.stan")

extract_comps <- function(Study_Trts) {

  # find components
  all_trts = unique(Study_Trts)
  comps = paste(all_trts, collapse = "+")
  comps = unique(strsplit(comps, split="\\+")[[1]][
    strsplit(comps, split="\\+")[[1]]!="\\+" ])

  # Extract interaction terms
  Interactions = c()
  for (s in Study_Trts) {
    Comps = strsplit(s, split="\\+")[[1]]
    for (c1 in Comps) {
      for (c2 in Comps) {
        Interactions = append(Interactions, paste(c1, c2, sep = "*"))
      }
    }
  }
  Interactions = unique(Interactions)
  # Remove interactions of the form comp*comp
  for (I in Interactions) {
    Comps = strsplit(I, split="\\*")[[1]]
    if (Comps[1] == Comps[2]) {
      Interactions = Interactions[-which(Interactions == I)]
    }
  }
  previous = Interactions[1]
  # Remove duplicates
  for (I in Interactions[2:length(Interactions)]) {
    Comps = strsplit(I, split="\\*")[[1]]
    for (p in previous) {
      if ((Comps[1] %in% strsplit(p, split="\\*")[[1]]) &
          (Comps[2] %in% strsplit(p, split="\\*")[[1]])) {
        Interactions = Interactions[-which(Interactions == I)]
        break
      }
    }
    previous = append(previous, I)
  }

  # Remove interactions that are not actually present in any treatment
  if (length(comps)>1) {
    M = matrix(c(""), nrow = length(comps), ncol = length(comps))
    for (i in 1:(length(comps)-1)) {
      for (j in (i+1):length(comps)) {
        present = "no"
        for (I in Interactions) {
          s = strsplit(I, split = "\\*")[[1]]
          if ((comps[i] %in% s) & (comps[j] %in% s)) {
            M[i, j] = I
            present = "yes"
          }
        }
        if (present == "no") {
          M[i, j] = "Not Present"
        }
      }
    }
    Interactions = c()
    for (i in 1:(length(comps)-1)) {
      for (j in (i+1):length(comps)) {
        Interactions = append(Interactions, M[i, j])
      }
    }
    
    Interactions = Interactions[Interactions != "Not Present"]
    
  } else {
    Interactions = NULL
  }
  

  return(list(Components = comps, Interactions = Interactions))
}

bcnma <- function(Data, Study_Trts, Study_Refs = NA, Study_Order, type,
                  Type_Indicator = NA, suppress_Int = TRUE, X_cont_names=NA,
                  Prior_Params = list(B = 5, mu_sd_prior = 10), X_cat_names=NA,
                  comp_priors = NA, fixed_efx = FALSE, Interact_terms = TRUE,
                  sig_prior_dist = 1, baseline = NA,
                  Outcome_Names = NA, base_fixed_efx = FALSE, base_interact = TRUE,
                  stan_settings = list(chains = 4, warmup = 10000, iter = 20000,
                                       thin = 1, seed = 123, cores = 4,
                                       control = list(adapt_delta = 0.9))) {
  
  if (TRUE %in% is.na(Study_Refs) & length(Study_Refs)==1) {
    Study_Refs = rep(NA, length(Study_Trts))
  }

  # Remove () characters and spaces around plus signs, as they break code
  Study_Trts = gsub("[()]", "", Study_Trts)
  Study_Refs = gsub("[()]", "", Study_Refs)
  Study_Order = gsub("[()]", "", Study_Order)
  Study_Trts = gsub("\\s*\\+\\s*", "+", Study_Trts)
  Study_Refs = gsub("\\s*\\+\\s*", "+", Study_Refs)

  # Add baseline component to all treatments and reference treatments
  if (!is.na(baseline)) {
    Old_Study_Trts = Study_Trts
    Old_Study_Refs = Study_Refs
    Study_Trts = paste0(baseline, "+", Study_Trts)
    split_Trts = str_split(Study_Trts, "\\+")
    for (i in 1:length(split_Trts)) {
      for (j in 1:length(split_Trts[[i]])) {
        if (j==1) {
          trt = split_Trts[[i]][j]
        } else if (j>1 & split_Trts[[i]][j] %in% str_split(trt, "\\+")[[1]]) {
          
        } else {
          trt = paste0(trt, "+", split_Trts[[i]][j])
        }
      }
      Study_Trts[i] = trt
    }
    Study_Refs = ifelse(!is.na(Study_Refs), paste0(baseline, "+", Study_Refs), NA)
    split_Trts = str_split(Study_Refs, "\\+")
    for (i in 1:length(split_Trts)) {
      for (j in 1:length(split_Trts[[i]])) {
        if (j==1) {
          trt = split_Trts[[i]][j]
        } else if (j>1 & split_Trts[[i]][j] %in% str_split(trt, "\\+")[[1]]) {
          
        } else {
          trt = paste0(trt, "+", split_Trts[[i]][j])
        }
      }
      Study_Refs[i] = trt
    }
  } else {
    Old_Study_Trts = Study_Trts
    Old_Study_Refs = Study_Refs
  }

  # Create Type_Indicator object if not provided
  if ((TRUE %in% is.na(Type_Indicator)) & length(Type_Indicator)==1 & type=="logodds") {
    Type_Indicator = rep(0, length(Study_Order))
  } else if ((TRUE %in% is.na(Type_Indicator)) & length(Type_Indicator)==1 & type == "binomial") {
    Type_Indicator = rep(1, length(Study_Order))
  }

  # Create Study_Refs object if not provided
  if ((TRUE %in% is.na(Study_Refs)) & length(Study_Refs)==1) {
    Study_Refs = rep(NA, length(Study_Order))
  } else {
    if (!is.na(baseline)) {
      for (i in 1:length(Study_Refs)) {
        if (!is.na(Study_Refs[i])) {
          Study_Refs[i] = paste0(baseline, "+", Study_Refs[i])
        }
      }
    }
  }

  # Process the covariates into proper form (convert categorical into integer)
  if (TRUE %in% !is.na(X_cont_names)) {
    meta_cont = 1
    X = as.matrix(Data[ , X_cont_names])
    colnames(X) = X_cont_names
    num_x = ncol(X)
  } else {
    meta_cont = 0
    num_x = 1
    X = matrix(c(0), nrow = nrow(Data), ncol = 1)
  }
  if (TRUE %in% !is.na(X_cat_names)) {
    meta_cat = 1
    X_cat = as.matrix(Data[ , X_cat_names])
    colnames(X_cat) = X_cat_names
    num_x_cat = ncol(X_cat)
  } else {
    meta_cat = 0
    num_x_cat = 1
    ctgs = 2
    X_cat = matrix(c(0), nrow = nrow(Data), ncol = 1)
  }

  # More processing of categorical vraiables
  num_cats <- c()
  cat_names <- list()
  X_cat_list = cat_nums = list()
  if (TRUE %in% !is.na(X_cat_names)) {
    for (i in 1:num_x_cat) {
      num_cats[i] = length(unique(X_cat[ , i]))
      cat_names <- rlist::list.append(cat_names, unique(X_cat[ , i]))
      cat_nums <- rlist::list.append(cat_nums,
                                       0:(length(unique(X_cat[ , i]))-1))
    }
    ctgs = max(num_cats)

    for (i in 1:num_x_cat) {
      X_Block = matrix(c(0), nrow = nrow(Data), ncol = ctgs-1)
      for (j in 1:length(X_cat[,i])) {
        if (which(X_cat[j,i] == unique(X_cat[ , i]))-1 > 0) {
          X_Block[j, which(X_cat[j,i] == unique(X_cat[ , i]))-1] = 1
        }
      }
      X_cat_list <- rlist::list.append(X_cat_list, X_Block)
    }
  } else {
    X_Block = matrix(c(0), nrow = nrow(Data), ncol = ctgs-1)
    X_cat_list <- rlist::list.append(X_cat_list, X_Block)
    num_cats = c(2)
  }
  
  # Creates the B and C matrices that are used later
  Create_Design = function(Study_Trts, Study_Refs, Study_Order, Data) {

    # Get components
    all_trts = unique(na.omit(append(Study_Trts, Study_Refs)))
    comps = paste(all_trts, collapse = "+")
    comps = unique(strsplit(comps, split="\\+")[[1]][
      strsplit(comps, split="\\+")[[1]]!="\\+" ])

    prim_trts = unique(Old_Study_Trts)

    # Creates C matrix
    Create_C = function(all_trts) {
      T = length(all_trts)
      C = matrix(c(0), ncol = length(comps), nrow = T)
      for (i in 1:T) {
        for (j in 1:length(comps)) {
          if (comps[j] %in% strsplit(all_trts[i], split="\\+")[[1]]) {
            C[i, j] = 1
          } else {
            C[i, j] = 0
          }
        }
      }
      return(list(C=C, c=length(comps)))
    }
    # The C matrix
    C = Create_C(all_trts)$C
    # Number of components
    c = Create_C(all_trts)$c

    # The number of studies
    J = length(unique(Study_Order))
    # The number of treatments
    T = length(all_trts)

    # Creates B matrix
    Create_B = function(all_trts, Study_Trts, Study_Refs, Study_Order) {
      Study_Refs_noNA = Study_Refs
      Study_Refs_noNA[is.na(Study_Refs)] = "No Reference Used"
      T = length(all_trts)
      B = matrix(c(0), nrow = length(Study_Order), ncol = T)
      B_2 = matrix(c(0), nrow = length(Study_Order), ncol = T)
      for (i in 1:length(Study_Order)) {
        for (j in 1:T) {
          if (all_trts[j] == Study_Trts[i]) {
            B[i,j] = 1
          } else {
            B[i,j] = 0
          }
          if (all_trts[j] == Study_Refs_noNA[i]) {
            B_2[i,j] = 1
          } else {
            B_2[i,j] = 0
          }
        }
      }
      B = cbind(B, B_2)
      return(B)
    }
    B = Create_B(all_trts, Study_Trts, Study_Refs, Study_Order)

    # The number of treatment arms per study
    Create_Trt_Arms = function(Study_Order) {
      Trt_Arms = c()
      studies = unique(Study_Order)
      for (i in 1:length(studies)) {
        Trt_Arms[i] = sum(studies[i] == Study_Order)
      }
      return(Trt_Arms)
    }
    Trt_Arms = Create_Trt_Arms(Study_Order)

    # Extract interaction terms
    Interactions = c()
    for (s in append(Study_Trts, Study_Refs)) {
      Comps = strsplit(s, split="\\+")[[1]]
      for (c1 in Comps) {
        for (c2 in Comps) {
          Interactions = append(Interactions, paste(c1, c2, sep = "*"))
        }
      }
    }
    Interactions = unique(Interactions)
    for (I in Interactions) {
      Comps = strsplit(I, split="\\*")[[1]]
      if (Comps[1] == Comps[2]) {
        Interactions = Interactions[-which(Interactions == I)]
      }
    }
    previous = Interactions[1]
    for (I in Interactions[2:length(Interactions)]) {
      Comps = strsplit(I, split="\\*")[[1]]
      for (p in previous) {
        if ((Comps[1] %in% strsplit(p, split="\\*")[[1]]) &
            (Comps[2] %in% strsplit(p, split="\\*")[[1]])) {
          Interactions = Interactions[-which(Interactions == I)]
          break
        }
      }
      previous = append(previous, I)
    }
    M = matrix(c(""), nrow = length(comps), ncol = length(comps))
    for (i in 1:(length(comps)-1)) {
      for (j in (i+1):length(comps)) {
        present = "no"
        for (I in Interactions) {
          s = strsplit(I, split = "\\*")[[1]]
          if ((comps[i] %in% s) & (comps[j] %in% s)) {
            M[i, j] = I
            present = "yes"
          }
        }
        if (present == "no") {
          M[i, j] = "Not Present"
        }
      }
    }
    Interactions = c()
    for (i in 1:(length(comps)-1)) {
      for (j in (i+1):length(comps)) {
        Interactions = append(Interactions, M[i, j])
      }
    }
    Interactions = Interactions[Interactions != "Not Present"]

    return(list(all_trts = all_trts, prim_trts = prim_trts, comps = comps,
                J = J, T = T, B = B, Trt_Arms = Trt_Arms, Study_Refs = Study_Refs,
                Study_Trts = Study_Trts, Study_Order = Study_Order,  C = C, c = c,
                Interactions = Interactions, Data = Data))

  }

  # Creates all the objects used in stan
  Stan_Helpers = function(Split_Design, type, comp_priors) {

    # Extract relevant objects from Split_Design
    Study_Trts = Split_Design$Study_Trts
    Study_Refs = Split_Design$Study_Refs
    Study_Order = Split_Design$Study_Order
    Trt_Arms = Split_Design$Trt_Arms
    Data = Split_Design$Data
    comps = Split_Design$comps
    all_trts = Split_Design$all_trts
    prim_trts = Split_Design$prim_trts
    Interactions = Split_Design$Interactions
    C = Split_Design$C
    c = Split_Design$c
    B = Split_Design$B
    T = Split_Design$T
    J = Split_Design$J

    # Create C matrix function, helpful to call later
    Create_C = function(all_trts) {
      T = length(all_trts)
      C = matrix(c(0), ncol = length(comps), nrow = T)
      for (i in 1:T) {
        for (j in 1:length(comps)) {
          if (comps[j] %in% strsplit(all_trts[i], split="\\+")[[1]]) {
            C[i, j] = 1
          } else {
            C[i, j] = 0
          }
        }
      }
      return(list(C=C, c=length(comps)))
    }

    # Split the B matrix into the primary treatment half,
    # and the reference treatment half
    B_P = B[, 1:T]
    B_R = B[, (T+1):(2*T)]
    B_clp = ifelse(B_P + B_R == 0, 0, 1)
    # Contains all possible interactions among components (and how many of them)
    Full_Int = t(B_P%*%C)%*%B_P%*%C + t(B_R%*%C)%*%B_R%*%C
    # Number of observed interactions among components
    if (Interact_terms) {
      obs_int = 0
      for (i in 1:(nrow(Full_Int)-1)) {
        for (j in (i+1):ncol(Full_Int)) {
          if (Full_Int[i,j] != 0) {
            obs_int = obs_int+1
          }
        }
      }
    } else {
      obs_int = 0
    }
    # Modify so that each term is assigned a number (components labeled 1 through c,
    # interaction terms counted starting at c+1)
    diag(Full_Int) = seq(by = 1, from = 1, to = c)
    count = c
    for (i in 1:(nrow(Full_Int)-1)) {
      for (k in (i+1):ncol(Full_Int)) {
        if (Full_Int[i,k] != 0) {
          count = count + 1
          Full_Int[i,k] = Full_Int[k,i] = count
        }
      }
    }

    # Total number of study specific component effect parameters
    Num_Coef = 0
    # Number of study specific component effect parameters, per study
    Coefs_perStudy = c()
    # Count variable for loop, where Coefs_perStudy is built
    Total_arms = 0
    if (Interact_terms) {
      for (s in unique(Study_Order)) {
        trts = Study_Trts[Study_Order == s]
        trts = append(trts, na.omit(Study_Refs[Study_Order == s]))
        sscomps = paste(trts, collapse = "+")
        sscomps = unique(strsplit(sscomps, split="\\+")[[1]][
          strsplit(sscomps, split="\\+")[[1]]!="\\+" ])
        int_terms = c()
        for (t in unique(trts)) {

          parts = strsplit(t, split = "\\+")[[1]]
          if (length(parts) > 1) {
            for (c1 in parts[1:(length(parts)-1)]) {
              for (c2 in parts[(which(parts==c1) + 1):length(parts)]) {
                term = paste(c1, c2, sep = "*")
                check = 0
                for (I in int_terms) {
                  if ( sum(strsplit(term, split = "\\*")[[1]] %in%
                           strsplit(I, split = "\\*")[[1]]) == 2 ) {
                    check = 1
                  }
                }
                if (check == 0) {
                  int_terms = append(int_terms, term)
                }
              }
            }
          }
          #parts = length(strsplit(t, "\\+")[[1]])
          #if (parts > 1) {
          #  total = total + factorial(parts)/(2*factorial(parts - 2))
          #}
        }
        Coefs_perStudy = append(Coefs_perStudy, length(sscomps) + length(int_terms))
      }
      Num_Coef = sum(Coefs_perStudy)
    } else {
      for (j in 1:J) {
        B_clp_j = B_clp[Study_Order == unique(Study_Order)[j], ]
        Num_Coef = Num_Coef + sum(colSums(B_clp_j%*%C) != 0)
        Coefs_perStudy[j] = sum(colSums(B_clp_j%*%C) != 0)
        Total_arms = Total_arms + Trt_Arms[j]
      }
    }

    # Creating block diagonal matrix (matrix M and N) - these are used in stan file
    # to select the study specific parameters belonging to each treatment arm
    Block_List_M = list()
    Block_List_N = list()
    # Vector that helps indexing correctly in the stan file, specifically for lining
    # up the study specific component parameters with the population average parameters
    Selector = c()
    if (Interact_terms) {

      Total_arms = 0
      for (j in 1:J) {
        
        B_P_j = B_P[Study_Order == unique(Study_Order)[j], ]
        B_R_j = B_R[Study_Order == unique(Study_Order)[j], ]

        B_P_j = matrix(B_P_j, ncol = ncol(B_P), byrow = FALSE)
        B_R_j = matrix(B_R_j, ncol = ncol(B_R), byrow = FALSE)

        X = B_P_j%*%C[ ,(colSums(B_P_j%*%C) != 0) | (colSums(B_R_j%*%C) != 0)]
        Y = B_R_j%*%C[ ,(colSums(B_R_j%*%C) != 0) | (colSums(B_P_j%*%C) != 0)]

        Comp_P_jk = B_P_j%*%C
        Comp_R_jk = B_R_j%*%C

        XY = ifelse(Comp_P_jk + Comp_R_jk == 0, 0, 1)
        XY = ifelse(apply(XY, 2, max) == 0, FALSE, TRUE)
        Sel_j = diag(Full_Int)[XY]
        sel = c()

        # 2 cases: only 1 component, or multiple, in the study
        if ((length(apply(X, 2, max)) == 1) & (length(apply(Y, 2, max)) == 1)) {
          X = X
          Y = Y
        } else {

          X_int = matrix(c(0), nrow = Trt_Arms[j], ncol = Coefs_perStudy[j] - ncol(X))
          Y_int = matrix(c(0), nrow = Trt_Arms[j], ncol = Coefs_perStudy[j] - ncol(Y))

          Sel_P_int = matrix(c(0), nrow = Trt_Arms[j], ncol = Coefs_perStudy[j] - length(Sel_j))
          Sel_R_int = matrix(c(0), nrow = Trt_Arms[j], ncol = Coefs_perStudy[j] - length(Sel_j))
          for (k in 1:Trt_Arms[j]) {
            W_k = outer(Y[k, ], Y[k, ])
            V_k = outer(X[k, ], X[k, ])

            # c by c matrix, with 1 if interaction is present, 0 if not
            Sel_P_k = outer(Comp_P_jk[k, ], Comp_P_jk[k, ])
            Sel_R_k = outer(Comp_R_jk[k, ], Comp_R_jk[k, ])
            # convert to logic
            Sel_P_k = ifelse(Sel_P_k == 0, FALSE, TRUE)
            Sel_R_k = ifelse(Sel_R_k == 0, FALSE, TRUE)

            if (k == 1) {
              X_int_pre = matrix(c(0), nrow = Trt_Arms[j], ncol = 0.5*ncol(V_k)*(ncol(V_k)-1))
              Y_int_pre = matrix(c(0), nrow = Trt_Arms[j], ncol = 0.5*ncol(W_k)*(ncol(W_k)-1))
            }
            w_k = c()
            v_k = c()
            sel_pk = c()
            sel_rk = c()
            full_int = c()
            for (i in 1:(nrow(V_k)-1)) {
              w_k = append(w_k, W_k[i, (i+1):ncol(W_k)])
              v_k = append(v_k, V_k[i, (i+1):ncol(V_k)])
            }
            for (i in 1:(nrow(Full_Int)-1)) {
              full_int = append(full_int, Full_Int[i, (i+1):ncol(Full_Int)])

              sel_pk = append(sel_pk, Sel_P_k[i, (i+1):ncol(Sel_P_k)])
              sel_rk = append(sel_rk, Sel_R_k[i, (i+1):ncol(Sel_R_k)])
            }
            X_int_pre[k, ] = v_k
            Y_int_pre[k, ] = w_k
            logic = ifelse(sel_pk | sel_rk, TRUE, FALSE)
            sel = append(sel, full_int[logic])
          }
          # Remove columns that don't have any interaction in any treatment arm,
          # in either primary or reference treatment
          X_int = X_int_pre[, (colSums(X_int_pre) != 0) | (colSums(Y_int_pre) != 0)]
          Y_int = Y_int_pre[, (colSums(X_int_pre) != 0) | (colSums(Y_int_pre) != 0)]

          if (Trt_Arms[j] == 1) {
            X_int = matrix(X_int, nrow = Trt_Arms[j], ncol = Coefs_perStudy[j] - ncol(X))
            Y_int = matrix(Y_int, nrow = Trt_Arms[j], ncol = Coefs_perStudy[j] - ncol(Y))
            X = cbind(X, X_int)
            Y = cbind(Y, Y_int)
          } else {
            X = cbind(X, X_int)
            Y = cbind(Y, Y_int)
          }

        }
        
        Block_List_M = rlist::list.append(Block_List_M, X)
        Block_List_N = rlist::list.append(Block_List_N, Y)
        Total_arms = Total_arms + Trt_Arms[j]
        Selector = append(Selector, append(Sel_j, sort(unique(sel))))
      }
      M = as.matrix(Matrix::bdiag(Block_List_M))
      N = as.matrix(Matrix::bdiag(Block_List_N))
      Selector = as.array(Selector)
    } else {

      Total_arms = 0
      for (j in 1:J) {

        B_P_j = B_P[Study_Order == unique(Study_Order)[j], ]
        B_R_j = B_R[Study_Order == unique(Study_Order)[j], ]

        B_P_j = matrix(B_P_j, ncol = ncol(B_P), byrow = FALSE)
        B_R_j = matrix(B_R_j, ncol = ncol(B_R), byrow = FALSE)

        X = B_P_j%*%C[ ,(colSums(B_P_j%*%C) != 0) | (colSums(B_R_j%*%C) != 0)]
        Y = B_R_j%*%C[ ,(colSums(B_R_j%*%C) != 0) | (colSums(B_P_j%*%C) != 0)]

        Comp_P_jk = B_P_j%*%C
        Comp_R_jk = B_R_j%*%C

        XY = ifelse(Comp_P_jk + Comp_R_jk == 0, 0, 1)
        XY = ifelse(apply(XY, 2, max) == 0, FALSE, TRUE)
        Sel_j = diag(Full_Int)[XY]

        Block_List_M = rlist::list.append(Block_List_M, X)
        Block_List_N = rlist::list.append(Block_List_N, Y)
        Total_arms = Total_arms + Trt_Arms[j]
        Selector = append(Selector, Sel_j)



        #B_j = B[(Total_arms + 1):(Total_arms + Trt_Arms[j]), ]
        #Block_List = rlist::list.append(Block_List, B_j%*%C[ ,(colSums(B_j%*%C) != 0)])
        #Num_Comp[j] = sum(colSums(B_j%*%C) != 0)
        #Total_arms = Total_arms + Trt_Arms[j]
      }
      
      M = as.matrix(Matrix::bdiag(Block_List_M))
      N = as.matrix(Matrix::bdiag(Block_List_N))
      Selector = as.array(Selector)

    }
    
    # Vector that helps indexing correctly in the stan file, specifically for lining
    # up the study specific component parameters with the population average parameters
    Comp_Count = c(0)
    for (j in 2:J) {
        Comp_Count[j] = Comp_Count[j-1] + Coefs_perStudy[j-1]
    }
    Comp_Count = as.array(Comp_Count)

    # Another C matrix to be used to obtain draws of treatment effects in stan file
    if (Interact_terms) {
      C_int = C
      C_int = cbind(C_int, matrix(c(0), ncol = obs_int, nrow = nrow(C_int)))
      for (i in 1:nrow(C_int)) {
        X = ifelse(C[i, ] == 0, FALSE, TRUE)
        X = Full_Int[X, X]
        v = as.vector(X)
        if (length(v[v>c]) > 0) {
          C_int[i, sort(v[v>c])] = 1
        }
      }
    } else {
      C_int = C
    }

    # Create priors on component effects (also suppress unidentifiable interactions)
    if (Interact_terms) {
      
      if (suppress_Int) {
        
        # Set variance to 0 on interactions that aren't identifiable
        # Determine whether each interaction present in study is identifiable
        Identifiable = rep(FALSE, length(Interactions))
        names(Identifiable) = Interactions
        for (I in Interactions) {
          parts = str_split(I, "\\*")[[1]]
          part_1 = FALSE
          part_2 = FALSE
          for (trt in Study_Trts) {
            if (trt == parts[1]) {
              part_1 = TRUE
            } else if (trt == parts[2]) {
              part_2 = TRUE
            }
          }
          if (part_1 & part_2) {
            Identifiable[I] = TRUE
          }
        }
        
        # Create ultra tight priors for unidentifiable interactions
        Tight_priors = matrix(c(0, 10^(-3)), nrow = 2, ncol = sum(!Identifiable))
        colnames(Tight_priors) = names(Identifiable[!Identifiable])
        
        # Check if user supplied priors; if yes, correct user supplied interactions
        # to be in correct order (as determined by extract_comps)
        if (class(comp_priors) == "logical") {
          comp_priors = as.data.frame(matrix(c(0), ncol = c+obs_int, nrow = 2))
          colnames(comp_priors) = append(comps, Interactions)
          comp_priors[names(Identifiable[!Identifiable])] = Tight_priors
        } else {
          for (col in colnames(comp_priors)) {
            parts = str_split(col, "\\*")[[1]]
            if ("*" %in% parts) {
              for (I in Interactions) {
                if (parts[1] %in% str_split(I, "\\*")[[1]] & 
                    parts[2] %in% str_split(I, "\\*")[[1]]) {
                  colnames(comp_priors)[colnames(comp_priors) == col] = I
                }
              }
            }
          }
          # Set priors NOT submitted by user, that are unidentifiable, to tight priors
          not_submitted = c()
          for (name in names(Identifiable[!Identifiable])) {
            if (!(name %in% colnames(comp_priors))) {
              not_submitted = append(not_submitted, name)
            }
          }
          comp_priors[not_submitted] = Tight_priors[, not_submitted]
        }
        
        Comp_Priors = as.data.frame(matrix(c(0), ncol = c+obs_int, nrow = 2))
        colnames(Comp_Priors) = append(comps, Interactions)
        for (I in append(comps, Interactions)) {
          if (!(I %in% colnames(comp_priors))) {
            Comp_Priors[I] = c(0, 0)
          } else if ((comp_priors[I])[2, 1] >= 0) {
            Comp_Priors[I] = comp_priors[I]
          }  else if ((comp_priors[I])[2, 1] < 0) {
            return("ERROR: priors on component effects, and their interactions, must
                have positive standard deviations.")
          }
        }
      } else {
        Identifiable = rep(FALSE, length(Interactions))
        names(Identifiable) = Interactions
        
        for (I in Interactions) {
            parts = str_split(I, "\\*")[[1]]
            part_1 = FALSE
            part_2 = FALSE
            for (trt in Study_Trts) {
              if (trt == parts[1]) {
                part_1 = TRUE
              } else if (trt == parts[2]) {
                part_2 = TRUE
              }
            }
            if (part_1 & part_2) {
              Identifiable[I] = TRUE
            }
        }

        # Check if user supplied priors; if yes, correct user supplied interactions
        # to be in correct order (as determined by extract_comps)
        if (class(comp_priors) == "logical") {
          comp_priors = as.data.frame(matrix(c(0), ncol = c+obs_int, nrow = 2))
          colnames(comp_priors) = append(comps, Interactions)
        } else {
          for (col in colnames(comp_priors)) {
            parts = str_split(col, "\\*")[[1]]
            if ("*" %in% parts) {
              for (I in Interactions) {
                if (parts[1] %in% str_split(I, "\\*")[[1]] & 
                    parts[2] %in% str_split(I, "\\*")[[1]]) {
                  colnames(comp_priors)[colnames(comp_priors) == col] = I
                }
              }
            }
          }
        }
        
        Comp_Priors = as.data.frame(matrix(c(0), ncol = c+obs_int, nrow = 2))
        colnames(Comp_Priors) = append(comps, Interactions)
        for (I in append(comps, Interactions)) {
          if (!(I %in% colnames(comp_priors))) {
            Comp_Priors[I] = c(0, 0)
          } else if ((comp_priors[I])[2, 1] >= 0) {
            Comp_Priors[I] = comp_priors[I]
          }  else if ((comp_priors[I])[2, 1] < 0) {
            return("ERROR: priors on component effects, and their interactions, must
                have positive standard deviations.")
          }
        }

      }

    } else {
      if (class(comp_priors) == "logical") {
        comp_priors = as.data.frame(matrix(c(0), ncol = c, nrow = 2))
        colnames(comp_priors) = comps
      }
      Comp_Priors = as.data.frame(matrix(c(0), ncol = c, nrow = 2))
      colnames(Comp_Priors) = comps
      for (I in comps) {
        if (!(I %in% colnames(comp_priors))) {
          Comp_Priors[I] = c(0, 0)
        } else if ((comp_priors[I])[2, 1] >= 0) {
          Comp_Priors[I] = comp_priors[I]
        }  else if ((comp_priors[I])[2, 1] < 0) {
          return("ERROR: priors on component effects, and their interactions, must
               have positive standard deviations.")
        }
      }

    }



    return(list(Num_Coef = Num_Coef, Coefs_perStudy = Coefs_perStudy,
                Total_arms = Total_arms, Num_Comp = Coefs_perStudy,
                Comp_Count = Comp_Count, Selector = Selector, C_int = C_int,
                obs_int = obs_int, Comp_Priors = as.matrix(Comp_Priors),
                c = c, C = C, B = B, M = M, N = N,
                J = J, T = T, Trt_Arms = Trt_Arms, Study_Trts = Study_Trts,
                all_trts = all_trts, comps = comps, prim_trts = prim_trts,
                Study_Order = Study_Order, Data = Data, Full_Int = Full_Int,
                Old_Int = list(Full_Int = Full_Int, obs_int = obs_int),
                Interactions = Interactions))

  }

  # Performs corrections to the stan objects created previously
  Corrections = function(Obj_For_STAN) {

    Num_Coef = Obj_For_STAN$Num_Coef
    C_int = Obj_For_STAN$C_int
    Comp_Count = Obj_For_STAN$Comp_Count
    Coefs_perStudy = Obj_For_STAN$Coefs_perStudy
    Selector = Obj_For_STAN$Selector
    Full_Int = Obj_For_STAN$Full_Int
    obs_int = Obj_For_STAN$obs_int
    comps = Obj_For_STAN$comps
    M = Obj_For_STAN$M
    N = Obj_For_STAN$N
    B = Obj_For_STAN$B
    C = Obj_For_STAN$C
    c = Obj_For_STAN$c
    T = Obj_For_STAN$T
    J = Obj_For_STAN$J

    # Create new objects that are corrected
    Num_Coef_new = Num_Coef
    C_int_new = C_int
    Coefs_perStudy_new = Coefs_perStudy
    Selector_new = Selector
    M_new = M
    N_new = N

    Interactions = extract_comps(append(Study_Trts, Study_Refs))$Interactions

    # Functions for creating C and B matrices, helpful later on
    Create_B = function(all_trts, Study_Trts, Study_Refs, Study_Order) {
      Study_Refs_noNA = Study_Refs
      Study_Refs_noNA[is.na(Study_Refs)] = "No Reference Used"
      T = length(all_trts)
      B = matrix(c(0), nrow = length(Study_Order), ncol = T)
      B_2 = matrix(c(0), nrow = length(Study_Order), ncol = T)
      for (i in 1:length(Study_Order)) {
        for (j in 1:T) {
          if (all_trts[j] == Study_Trts[i]) {
            B[i,j] = 1
          } else {
            B[i,j] = 0
          }
          if (all_trts[j] == Study_Refs_noNA[i]) {
            B_2[i,j] = 1
          } else {
            B_2[i,j] = 0
          }
        }
      }
      B = cbind(B, B_2)
      return(B)
    }
    
    Create_C = function(all_trts) {
        T = length(all_trts)
        C = matrix(c(0), ncol = length(comps), nrow = T)
        for (i in 1:T) {
            for (j in 1:length(comps)) {
                if (comps[j] %in% strsplit(all_trts[i], split="\\+")[[1]]) {
                    C[i, j] = 1
                } else {
                    C[i, j] = 0
                }
            }
        }
        return(list(C=C, c=length(comps)))
    }

    # Correct the various stan objects based on interactions
    if (Interact_terms & !base_interact) {

        # Remove entries corresponding to baseline*comp
        j = 1
        count = 0
        decrease = 0
        for_Removal = c()
        for (i in 1:length(Selector)) {
            count = count + 1
            if (Selector[i] %in% Full_Int[1, 2:ncol(Full_Int)]) {
                for_Removal = append(for_Removal, i)
                decrease = decrease + 1
            }
            if (Coefs_perStudy[j] == count) {
                Coefs_perStudy_new[j] = Coefs_perStudy_new[j] - decrease
                decrease = 0
                j = j + 1
                count = 0
            }
        }
        if (!is.null(for_Removal)) {
          Selector_new = Selector_new[-for_Removal]
          M_new = M_new[, -for_Removal]
          N_new = N_new[, -for_Removal]
        }
        
        Comp_Count_new = c(0)
        for (j in 2:J) {
            Comp_Count_new[j] = Comp_Count_new[j-1] + Coefs_perStudy_new[j-1]
        }
        Comp_Count_new = as.array(Comp_Count_new)

        # Create new C_int matrix (also modify Full_Int to remove baseline*comps)
        Full_Int_new = Full_Int
        Full_Int_new[1, 2:ncol(Full_Int)] = 0
        Full_Int_new[2:ncol(Full_Int), 1] = 0
        # update observed interactions
        obs_int = 0
        for (i in 1:(nrow(Full_Int_new)-1)) {
            for (j in (i+1):ncol(Full_Int_new)) {
                if (Full_Int_new[i,j] != 0) {
                    obs_int = obs_int+1
                }
            }
        }
        count = c
        for (i in 1:(nrow(Full_Int_new)-1)) {
          for (k in (i+1):ncol(Full_Int_new)) {
            if (Full_Int_new[i,k] != 0) {
              count = count + 1
              Full_Int_new[i,k] = Full_Int_new[k,i] = count
            }
          }
        }
        C_int = C
        C_int = cbind(C_int, matrix(c(0), ncol = obs_int, nrow = nrow(C_int)))
        for (i in 1:nrow(C_int)) {
            X = ifelse(C[i, ] == 0, FALSE, TRUE)
            X = Full_Int_new[X, X]
            v = as.vector(X)
            if (length(v[v>c]) > 0) {
              C_int[i, sort(v[v>c])] = 1
            }
        }
        C_int_abs = C_int
        C_int[ , which(baseline == comps)] = rep(0, nrow(C_int))

        # Remove baseline interactions from Interactions
        for_Removal = c()
        for (i in 1:length(Interactions)) {
            parts = strsplit(Interactions[i], split="\\*")[[1]]
            if (baseline %in% parts) {
                for_Removal = append(for_Removal, i)
            }
        }
        if (!is.null(for_Removal)) {
          Interactions = Interactions[-for_Removal]
        }

        # Correct numbering of Selector using updated Full_Int
        for (k in 1:length(Selector_new)) {
          for (i in 1:(nrow(Full_Int_new)-1)) {
            for (j in (i+1):(ncol(Full_Int_new))) {
              
              Selector_new[k] = ifelse(Full_Int[j, i] == Selector_new[k], Full_Int_new[j, i], Selector_new[k])

            }
          }
        }
        
    } else if (Interact_terms & base_interact) {

        old_all_trts = unique(na.omit(append(Old_Study_Trts, Old_Study_Refs)))
        old_B = Create_B(old_all_trts, Old_Study_Trts, Old_Study_Refs, Study_Order)
        old_C = Create_C(old_all_trts)$C
        T = length(old_all_trts)
        
        # Create new Full_Int matrix, that omits nonreal baseline interactions
        # (using old_Study_Trts without baseline added to everything)
        B_P = old_B[, 1:T]
        B_R = old_B[, (T+1):(2*T)]
        B_clp = ifelse(B_P + B_R == 0, 0, 1)
        
        # Contains all possible interactions among components (and how many of them)
        Full_Int_new = t(B_P%*%old_C)%*%B_P%*%old_C + t(B_R%*%old_C)%*%B_R%*%old_C
        # Number of observed interactions among components
        if (Interact_terms) {
            obs_int = 0
            for (i in 1:(nrow(Full_Int_new)-1)) {
                for (j in (i+1):ncol(Full_Int_new)) {
                    if (Full_Int_new[i,j] != 0) {
                        obs_int = obs_int+1
                    }
                }
            }
        } else {
            obs_int = 0
        }
        # Modify so that each term is assigned a number (components labeled 1 through c,
        # interaction terms counted starting at c+1)
        diag(Full_Int_new) = seq(by = 1, from = 1, to = c)
        count = c
        for (i in 1:(nrow(Full_Int_new)-1)) {
            for (k in (i+1):ncol(Full_Int_new)) {
                if (Full_Int_new[i,k] != 0) {
                    count = count + 1
                    Full_Int_new[i,k] = Full_Int_new[k,i] = count
                }
            }
        }


        # Remove entries corresponding to nonreal baseline*comp
        j = 1
        count = 0
        decrease = 0
        for_Removal = c()
        for (i in 1:length(Selector)) {
            count = count + 1
            if (!(Selector[i] %in% Full_Int_new)) {
                for_Removal = append(for_Removal, i)
                decrease = decrease + 1
            }
            if (Coefs_perStudy[j] == count) {
                Coefs_perStudy_new[j] = Coefs_perStudy_new[j] - decrease
                decrease = 0
                j = j + 1
                count = 0
            }
        }
        if (!is.null(for_Removal)) {
          Selector_new = Selector_new[-for_Removal]
          M_new = M_new[, -for_Removal]
          N_new = N_new[, -for_Removal]
        }

        Comp_Count_new = c(0)
        for (j in 2:J) {
            Comp_Count_new[j] = Comp_Count_new[j-1] + Coefs_perStudy_new[j-1]
        }
        Comp_Count_new = as.array(Comp_Count_new)
        
        # Create new C_int matrix
        C_int = C
        C_int = cbind(C_int, matrix(c(0), ncol = obs_int, nrow = nrow(C_int)))
        for (i in 1:nrow(C_int)) {
            X = ifelse(C[i, ] == 0, FALSE, TRUE)
            X = Full_Int_new[X, X]
            v = as.vector(X)
            if (length(v[v>c]) > 0) {
            C_int[i, sort(v[v>c])] = 1
            }
        }
        C_int_abs = C_int
        C_int[ , which(baseline == comps)] = rep(0, nrow(C_int))

        Interactions = extract_comps(append(Old_Study_Trts, Old_Study_Refs))$Interactions
        
    }

    for (i in 1:length(Old_Study_Trts)) {
        parts_1 = strsplit(Old_Study_Trts[i], split="\\+")[[1]]
        parts_2 = strsplit(Old_Study_Refs[i], split="\\+")[[1]]
        if (baseline %in% parts_1) {
            k = which(1 == M_new[i, ])[1]
            M_new[i, k] = 1
        }
        if (baseline %in% parts_2) {
            k = which(1 == N_new[i, ])[1]
            N_new[i, k] = 1
        }
    }

    Num_Coef_new = length(Selector_new)
    if (!Interact_terms) {
      C_int_abs = C_int
      C_int_abs[ , which(baseline == comps)] = rep(1, nrow(C_int_abs))
      C_int[ , which(baseline == comps)] = rep(0, nrow(C_int))
      Comp_Count_new = Comp_Count
    }
    old_all_trts = unique(na.omit(append(Old_Study_Trts, Old_Study_Refs)))

    # Create priors on component effects
    if (Interact_terms) {
      
      if (suppress_Int) {
        # Set variance to 0 on interactions that aren't identifiable
        # Determine whether each interaction present in study is identifiable
        Identifiable = rep(FALSE, length(Interactions))
        names(Identifiable) = Interactions
        for (I in Interactions) {
          parts = str_split(I, "\\*")[[1]]
          part_1 = FALSE
          part_2 = FALSE
          for (trt in Old_Study_Trts) {
            if (trt == parts[1]) {
              part_1 = TRUE
            } else if (trt == parts[2]) {
              part_2 = TRUE
            }
          }
          if (part_1 & part_2) {
            Identifiable[I] = TRUE
          }
        }
        
        # Create ultra tight priors for unidentifiable interactions
        Tight_priors = matrix(c(0, 10^(-2)), nrow = 2, ncol = sum(!Identifiable))
        colnames(Tight_priors) = names(Identifiable[!Identifiable])
        
        # Check if user supplied priors; if yes, correct user supplied interactions
        # to be in correct order (as determined by extract_comps)
        if (class(comp_priors) == "logical") {
          comp_priors = as.data.frame(matrix(c(0), ncol = c+obs_int, nrow = 2))
          colnames(comp_priors) = append(comps, Interactions)
          comp_priors[names(Identifiable[!Identifiable])] = Tight_priors
        } else {
          for (col in colnames(comp_priors)) {
            parts = str_split(col, "\\*")[[1]]
            if ("*" %in% parts) {
              for (I in Interactions) {
                if (parts[1] %in% str_split(I, "\\*")[[1]] & 
                    parts[2] %in% str_split(I, "\\*")[[1]]) {
                  colnames(comp_priors)[colnames(comp_priors) == col] = I
                }
              }
            }
          }
          # Set priors NOT submitted by user, that are unidentifiable, to tight priors
          not_submitted = c()
          for (name in names(Identifiable[!Identifiable])) {
            if (!(name %in% colnames(comp_priors))) {
              not_submitted = append(not_submitted, name)
            }
          }
          comp_priors[not_submitted] = Tight_priors[, not_submitted]
        }
        
        Comp_Priors = as.data.frame(matrix(c(0), ncol = c+obs_int, nrow = 2))
        colnames(Comp_Priors) = append(comps, Interactions)
        for (I in append(comps, Interactions)) {
          if (!(I %in% colnames(comp_priors))) {
            Comp_Priors[I] = c(0, 0)
          } else if ((comp_priors[I])[2, 1] >= 0) {
            Comp_Priors[I] = comp_priors[I]
          }  else if ((comp_priors[I])[2, 1] < 0) {
            return("ERROR: priors on component effects, and their interactions, must
                have positive standard deviations.")
          }
        }
      } else {
        Identifiable = rep(FALSE, length(Interactions))
        names(Identifiable) = Interactions
        
        for (I in Interactions) {
            parts = str_split(I, "\\*")[[1]]
            part_1 = FALSE
            part_2 = FALSE
            for (trt in Old_Study_Trts) {
              if (trt == parts[1]) {
                part_1 = TRUE
              } else if (trt == parts[2]) {
                part_2 = TRUE
              }
            }
            if (part_1 & part_2) {
              Identifiable[I] = TRUE
            }
        }

        # Check if user supplied priors; if yes, correct user supplied interactions
        # to be in correct order (as determined by extract_comps)
        if (class(comp_priors) == "logical") {
          comp_priors = as.data.frame(matrix(c(0), ncol = c+obs_int, nrow = 2))
          colnames(comp_priors) = append(comps, Interactions)
        } else {
          for (col in colnames(comp_priors)) {
            parts = str_split(col, "\\*")[[1]]
            if ("*" %in% parts) {
              for (I in Interactions) {
                if (parts[1] %in% str_split(I, "\\*")[[1]] & 
                    parts[2] %in% str_split(I, "\\*")[[1]]) {
                  colnames(comp_priors)[colnames(comp_priors) == col] = I
                }
              }
            }
          }
        }
        
        Comp_Priors = as.data.frame(matrix(c(0), ncol = c+obs_int, nrow = 2))
        colnames(Comp_Priors) = append(comps, Interactions)
        for (I in append(comps, Interactions)) {
          if (!(I %in% colnames(comp_priors))) {
            Comp_Priors[I] = c(0, 0)
          } else if ((comp_priors[I])[2, 1] >= 0) {
            Comp_Priors[I] = comp_priors[I]
          }  else if ((comp_priors[I])[2, 1] < 0) {
            return("ERROR: priors on component effects, and their interactions, must
                have positive standard deviations.")
          }
        }

      }
      
    } else {
      if (class(comp_priors) == "logical") {
        comp_priors = as.data.frame(matrix(c(0), ncol = c, nrow = 2))
        colnames(comp_priors) = comps
      }
      Comp_Priors = as.data.frame(matrix(c(0), ncol = c, nrow = 2))
      colnames(Comp_Priors) = comps
      for (I in comps) {
        if (!(I %in% colnames(comp_priors))) {
          Comp_Priors[I] = c(0, 0)
        } else if ((comp_priors[I])[2, 1] >= 0) {
          Comp_Priors[I] = comp_priors[I]
        }  else if ((comp_priors[I])[2, 1] < 0) {
          return("ERROR: priors on component effects, and their interactions, must
               have positive standard deviations.")
        }
      }

    }
    
    # Crete New_Int object for use in the Trt_Results_select function later
    if (Interact_terms) {
      New_Int = list(Full_Int_new = Full_Int_new, obs_int = obs_int)
    } else {
      New_Int = list(Full_Int_new = Full_Int, obs_int = obs_int)
    }

    return(list(Selector = Selector_new, Comp_Count = Comp_Count_new, C_int = C_int,
                M = M_new, N = N_new, Coefs_perStudy = Coefs_perStudy_new,
                Num_Coef = Num_Coef_new, all_trts = Obj_For_STAN$all_trts,
                prim_trts = Obj_For_STAN$prim_trts, comps = Obj_For_STAN$comps, 
                Study_Trts = Obj_For_STAN$Study_Trts, Study_Order = Obj_For_STAN$Study_Order,
                Trt_Arms = Obj_For_STAN$Trt_Arms, Data = Obj_For_STAN$Data, 
                Comp_Priors = Comp_Priors, Interactions = Interactions,
                c = Obj_For_STAN$c, obs_int = obs_int, T = Obj_For_STAN$T,
                J = Obj_For_STAN$J, K = Obj_For_STAN$K,
                Num_Comp = Coefs_perStudy_new, old_all_trts = old_all_trts,
                New_Int = New_Int,
                C_int_abs = C_int_abs))

  }

  # Runs stan to obtain draws from posterior
  Run_Model = function(Obj_For_STAN, Prior_Params, type, stan_settings) {
    
    # Extract relevant objects from Obj_For_STAN
    all_trts = Obj_For_STAN$old_all_trts
    prim_trts = Obj_For_STAN$prim_trts
    comps = Obj_For_STAN$comps
    if (is.na(baseline)) {
      Study_Trts = Obj_For_STAN$Study_Trts
    } else {
      Study_Trts = Old_Study_Trts
    }
    Study_Order = Obj_For_STAN$Study_Order
    Trt_Arms = Obj_For_STAN$Trt_Arms
    Data = Obj_For_STAN$Data
    Comp_Priors = Obj_For_STAN$Comp_Priors
    Interactions = Obj_For_STAN$Interactions
    c = Obj_For_STAN$c
    obs_int = Obj_For_STAN$obs_int
    T = Obj_For_STAN$T
    J = Obj_For_STAN$J
    M = Obj_For_STAN$M
    N = Obj_For_STAN$N
    Num_Coef = Obj_For_STAN$Num_Coef
    Num_Comp = Obj_For_STAN$Num_Comp
    C_int = Obj_For_STAN$C_int
    C_int_abs = Obj_For_STAN$C_int_abs
    Comp_Count = Obj_For_STAN$Comp_Count
    Coefs_perStudy = Obj_For_STAN$Coefs_perStudy
    Selector = Obj_For_STAN$Selector

    # If baseline isn't provided, make absolute and relative trt effects the same
    if (is.null(C_int_abs)) {
      C_int_abs = C_int
    }
    
    # Create correct stan data list, to be sent to stan
    if (type == "continuous") {

      stan_data = list(J = J, c = c+obs_int, T=T, M = M, N = N, num_x = num_x,
                       Y = Data$Outcome, Conjugate = Data$Conjugate, X = X,
                       Num_Coef = Num_Coef, Comp_Priors = Comp_Priors,
                       C = Coefs_perStudy, C_int = C_int, Comp_Count = Comp_Count,
                       Selector = Selector, type = 0, Indicator = rep(0, nrow(Data)),
                       AllArms = nrow(Data), sig_prior_dist=1,
                       fixed_efx = ifelse(fixed_efx, 1, 0),
                       B = Prior_Params$B, mu_sd_prior = Prior_Params$mu_sd_prior,
                       num_x_cat = num_x_cat, ctgs = ctgs-1, X_cat = X_cat_list,
                       meta_cont = meta_cont, meta_cat = meta_cat,
                       num_cats = as.array(num_cats-1), K=1, C_int_abs = C_int_abs,
                       base_fixed_efx = ifelse(base_fixed_efx, 1, 0), obs_int=obs_int,
                       Ord_Counts = matrix(c(0), nrow=nrow(Data), ncol=1))

    } else if (type=="logodds" | type=="binomial") {
      
      stan_data = list(J = J, c = c+obs_int, T=T, M = M, N = N, num_x = num_x,
                       Y = Data$Outcome, Conjugate = Data$Conjugate, X = X,
                       Num_Coef = Num_Coef, Comp_Priors = Comp_Priors,
                       C = Coefs_perStudy, C_int = C_int, Comp_Count = Comp_Count,
                       Selector = Selector, type = 0, Indicator = Type_Indicator,
                       AllArms = nrow(Data), sig_prior_dist=1,
                       fixed_efx = ifelse(fixed_efx, 1, 0),
                       B = Prior_Params$B, mu_sd_prior = Prior_Params$mu_sd_prior,
                       num_x_cat = num_x_cat, ctgs = ctgs-1, X_cat = X_cat_list,
                       meta_cont = meta_cont, meta_cat = meta_cat,
                       num_cats = as.array(num_cats-1), K=1, C_int_abs = C_int_abs,
                       base_fixed_efx = ifelse(base_fixed_efx, 1, 0), obs_int=obs_int,
                       Ord_Counts = matrix(c(0), nrow=nrow(Data), ncol=1))

    } else if (type == "binomial") {

      stan_data = list(J = J, c = c+obs_int, T=T, Y = as.array(Data$Outcome),
                       M = M, Conjugate =as.array(Data$Conjugate),
                       Indicator = rep(1, nrow(Data)),
                       N = N, Num_Coef = Num_Coef, C = Coefs_perStudy,
                       C_int = C_int, Comp_Count = Comp_Count, type = 1,
                       AllArms = nrow(Data), Comp_Priors = Comp_Priors, X = X,
                       fixed_efx = ifelse(fixed_efx, 1, 0),
                       Selector = Selector, num_x = num_x,
                       B = Prior_Params$B, mu_sd_prior = Prior_Params$mu_sd_prior,
                       Indicator = rep(1, nrow(Data)), sig_prior_dist=1,
                       num_x_cat = num_x_cat, ctgs = ctgs-1, X_cat = X_cat_list,
                       meta_cont = meta_cont, meta_cat = meta_cat,
                       num_cats = as.array(num_cats-1), K=1, C_int_abs = C_int_abs,
                       base_fixed_efx = ifelse(base_fixed_efx, 1, 0), obs_int=obs_int,
                       Ord_Counts = matrix(c(0), nrow=nrow(Data), ncol=1))

    } else if (type == "count") {

      stan_data = list(J = J, c = c+obs_int, T=T, Y = as.array(Data$Outcome),
                       Conjugate = as.array(Data$Conjugate),
                       Num_Coef = Num_Coef, C = Coefs_perStudy, C_int = C_int,
                       M = M, N = N, Comp_Count = Comp_Count, Selector = Selector,
                       AllArms = nrow(Data), Comp_Priors = Comp_Priors,
                       fixed_efx = ifelse(fixed_efx, 1, 0),
                       B = Prior_Params$B, type = 2, C_int_abs = C_int_abs,
                       mu_sd_prior = Prior_Params$mu_sd_prior, X = X, num_x = num_x,
                       lam_sd = Prior_Params$lam_sd, Indicator = rep(1, nrow(Data)),
                       num_x_cat = num_x_cat, ctgs = ctgs-1, X_cat = X_cat_list,
                       meta_cont = meta_cont, meta_cat = meta_cat, sig_prior_dist=1,
                       num_cats = as.array(num_cats-1),
                       base_fixed_efx = ifelse(base_fixed_efx, 1, 0), obs_int=obs_int,
                       K=1, Ord_Counts = matrix(c(0), nrow=nrow(Data), ncol=1))

    } else if (type == "negative binomial") {

      stan_data = list(J = J, c = c+obs_int, T=T, Y = as.array(Data$Outcome),                       
                       Conjugate = as.array(Data$Conjugate),
                       Num_Coef = Num_Coef, C = Coefs_perStudy, C_int = C_int,
                       M = M, N = N, Comp_Count = Comp_Count, Selector = Selector,
                       AllArms = nrow(Data), Comp_Priors = Comp_Priors,
                       fixed_efx = ifelse(fixed_efx, 1, 0),
                       B = Prior_Params$B, type = 3, C_int_abs = C_int_abs,
                       mu_sd_prior = Prior_Params$mu_sd_prior, X = X, num_x = num_x,
                       lam_sd = Prior_Params$lam_sd, Indicator = rep(1, nrow(Data)),
                       num_x_cat = num_x_cat, ctgs = ctgs-1, X_cat = X_cat_list,
                       meta_cont = meta_cont, meta_cat = meta_cat, sig_prior_dist=1,
                       num_cats = as.array(num_cats-1), K=1,
                       base_fixed_efx = ifelse(base_fixed_efx, 1, 0), obs_int=obs_int,
                       Ord_Counts = matrix(c(0), nrow=nrow(Data), ncol=1))

    } else if (type == "binomial cloglog") {

      stan_data = list(J = J, c = c+obs_int, T=T, Y = as.array(Data$Outcome),
                       Conjugate = as.array(Data$Conjugate),
                       Num_Coef = Num_Coef, C = Coefs_perStudy, C_int = C_int,
                       M = M, N = N, Comp_Count = Comp_Count, Selector = Selector,
                       AllArms = nrow(Data), Comp_Priors = Comp_Priors,
                       fixed_efx = ifelse(fixed_efx, 1, 0),
                       B = Prior_Params$B, type = 4, C_int_abs = C_int_abs,
                       mu_sd_prior = Prior_Params$mu_sd_prior, X = X, num_x = num_x,
                       lam_sd = Prior_Params$lam_sd, Indicator = rep(1, nrow(Data)),
                       num_x_cat = num_x_cat, ctgs = ctgs-1, X_cat = X_cat_list,
                       meta_cont = meta_cont, meta_cat = meta_cat, sig_prior_dist=1,
                       num_cats = as.array(num_cats-1), K=1,
                       base_fixed_efx = ifelse(base_fixed_efx, 1, 0), obs_int=obs_int,
                       Ord_Counts = matrix(c(0), nrow=nrow(Data), ncol=1))

    } else if (type == "ordinal probit") {
      
      Ord_Counts = as.matrix(Data[Outcome_Names])

      stan_data = list(J = J, c = c+obs_int, T=T, Conjugate = rep(1, nrow(Data)),
                       Z = rep(1, nrow(Data)), Count = rep(1, nrow(Data)),
                       Y = rep(1, nrow(Data)), SDE = rep(1, nrow(Data)),
                       Num_Coef = Num_Coef, C = Coefs_perStudy, C_int = C_int,
                       M = M, N = N, Comp_Count = Comp_Count, Selector = Selector,
                       AllArms = nrow(Data), Comp_Priors = Comp_Priors,
                       fixed_efx = ifelse(fixed_efx, 1, 0),
                       B = Prior_Params$B, type = 5, C_int_abs = C_int_abs,
                       mu_sd_prior = Prior_Params$mu_sd_prior, X = X, num_x = num_x,
                       lam_sd = Prior_Params$lam_sd, Indicator = rep(1, nrow(Data)),
                       num_x_cat = num_x_cat, ctgs = ctgs-1, X_cat = X_cat_list,
                       meta_cont = meta_cont, meta_cat = meta_cat, sig_prior_dist=1,
                       num_cats = as.array(num_cats-1),
                       base_fixed_efx = ifelse(base_fixed_efx, 1, 0), obs_int=obs_int,
                       K=length(Outcome_Names), Ord_Counts = Ord_Counts)

    } else {
      return( "ERROR: inputted data type is not supported." )
    }
    
    # Check that stan_settings has the required settings; of not, add them
    to_check = c("chains", "warmup", "iter", "thin", "seed", "control", "cores")
    default_settings = list(chains = 4, warmup = 10000, iter = 20000,
                            thin = 1, seed = 123, cores = 4,
                            control = list(adapt_delta = 0.9))
    og_settings = names(stan_settings)
    miss_settings = c()
    for (setting in to_check) {
      if (is.null(stan_settings[[setting]])) {
        miss_settings = append(miss_settings, setting)
        stan_settings = rlist::list.append(stan_settings, default_settings[[setting]])
      }
    }
    names(stan_settings) = append(og_settings, miss_settings)
    
    Stan_Out <- sampling(model, data = stan_data, chains = stan_settings$chains,
                         warmup = stan_settings$warmup, iter = stan_settings$iter,
                         thin = stan_settings$thin, seed = stan_settings$seed,
                         control = stan_settings$control, cores = stan_settings$cores)
                         
    # Obtain and name draws of various parameters
    if (Interact_terms) {

      Mu = as.data.frame(extract(Stan_Out, pars = "mu")$mu)
      colnames(Mu) = append(comps, Interactions)
      Sigma = as.data.frame(extract(Stan_Out, pars = "sigma")$sigma)
      colnames(Sigma) = "Sigma"
      Trt_Effects = as.data.frame(extract(Stan_Out, pars = "Trt_Effects")$Trt_Effects)
      Trt_Effects = as.data.frame(Trt_Effects)
      colnames(Trt_Effects) = all_trts
      Rel_Trt_Efx = as.data.frame(extract(Stan_Out, pars = "Rel_Trt_Efx")$Rel_Trt_Efx)
      Rel_Trt_Efx = as.data.frame(Rel_Trt_Efx)
      colnames(Rel_Trt_Efx) = all_trts
      SSMu = as.data.frame(extract(Stan_Out, pars = "mu_j")$mu_j)
      comp_names = append(comps, Interactions)[Selector]
      i=1
      for (j in 1:length(unique(Study_Order))) {
        for (k in 1:Coefs_perStudy[j]) {
          comp_names[i] = paste0(comp_names[i], "_", unique(Study_Order)[j], ".")
          i = i+1
        }
      }
      colnames(SSMu) = comp_names
      SSTrt_Effects = as.data.frame(extract(Stan_Out, pars = "SSTrt_Effects")$SSTrt_Effects)
      trt_names = c()
      i = 1
      for (s in Study_Order) {
        trt_names = append(trt_names, paste0(Study_Trts[i], "_", s, "."))
        i = i+1
      }
      colnames(SSTrt_Effects) = trt_names
      if (TRUE %in% !is.na(X_cont_names)){
        Beta_cont = as.data.frame(extract(Stan_Out, pars = "beta_cont")$beta_cont)
        colnames(Beta_cont) = X_cont_names
      } else {
        Beta_cont = NA
      }
      if (TRUE %in% !is.na(X_cat_names)) {
        Beta_cat <- list()
        for (i in 1:length(X_cat_names)) {
          params <- as.data.frame(extract(Stan_Out, pars = "beta_cat")$beta_cat[ ,i, ])
          colnames(params) = cat_names[[i]][2:length(cat_names[[i]])]
          Beta_cat = rlist::list.append(Beta_cat, params)
        }
        names(Beta_cat) = X_cat_names
      } else {
        Beta_cat = NA
      }

    } else {

      Mu = as.data.frame(extract(Stan_Out, pars = "mu")$mu)
      colnames(Mu) = comps
      Sigma = as.data.frame(extract(Stan_Out, pars = "sigma")$sigma)
      colnames(Sigma) = "Sigma"
      Trt_Effects = extract(Stan_Out, pars = "Trt_Effects")$Trt_Effects
      Trt_Effects = as.data.frame(Trt_Effects)
      colnames(Trt_Effects) = all_trts
      Rel_Trt_Efx = as.data.frame(extract(Stan_Out, pars = "Rel_Trt_Efx")$Rel_Trt_Efx)
      Rel_Trt_Efx = as.data.frame(Rel_Trt_Efx)
      colnames(Rel_Trt_Efx) = all_trts
      SSMu = as.data.frame(extract(Stan_Out, pars = "mu_j")$mu_j)
      comp_names = comps[Selector]
      i=1
      for (j in 1:length(unique(Study_Order))) {
        for (k in 1:Coefs_perStudy[j]) {
          comp_names[i] = paste0(comp_names[i], "_", unique(Study_Order)[j], ".")
          i = i+1
        }
      }
      colnames(SSMu) = comp_names
      SSTrt_Effects = as.data.frame(extract(Stan_Out, pars = "SSTrt_Effects")$SSTrt_Effects)
      trt_names = c()
      i = 1
      for (s in Study_Order) {
        trt_names = append(trt_names, paste0(Study_Trts[i], "_", s, "."))
        i = i+1
      }
      colnames(SSTrt_Effects) = trt_names
      if (TRUE %in% !is.na(X_cont_names)){
        Beta_cont = as.data.frame(extract(Stan_Out, pars = "beta_cont")$beta_cont)
        colnames(Beta_cont) = X_cont_names
      } else {
        Beta_cont = NA
      }
      if (TRUE %in% !is.na(X_cat_names)) {
        Beta_cat <- list()
        for (i in 1:length(X_cat_names)) {
          params <- as.data.frame(extract(Stan_Out, pars = "beta_cat")$beta_cat[ ,i, ])
          colnames(params) = cat_names[[i]][2:length(cat_names[[i]])]
          Beta_cat = rlist::list.append(Beta_cat, params)
        }
        names(Beta_cat) = X_cat_names
      } else {
        Beta_cat = NA
      }

    }
    
    return(list(Stan_Out = Stan_Out, comps = comps, all_trts = all_trts,
                Interactions = Interactions, Obj_For_STAN = Obj_For_STAN,
                Type_Indicator = Type_Indicator, prim_trts = prim_trts,
                Prior_Params = Prior_Params, type = type, X = X, Data = Data,
                Draws = list(Mu = Mu, SSMu = SSMu, Sigma = Sigma,
                             Beta_cont = Beta_cont, Beta_cat = Beta_cat,
                             Trt_Effects = Trt_Effects, Rel_Trt_Efx = Rel_Trt_Efx,
                             SSTrt_Effects = SSTrt_Effects)))

  }

  # Produces tables and plots of component effect estimates
  Component_Results = function(Model) {

    Stan_Out = Model$Stan_Out
    Study_Order = Model$Obj_For_STAN$Study_Order
    comps = Model$comps
    Interactions = Model$Interactions
    all_trts = Model$all_trts
    type = Model$type
    Interactions = Model$Interactions

    if (type == "continuous") {
      Label = "Outcome"
    } else if (type %in% c("logodds", "binomial", "binomial cloglog")) {
      Label = "Log Odds"
    } else if (type == "count") {
      Label = "Log Lambda"
    } else if (type == "negative binomial") {
      Label = "Log Mu"
    } else if (type == "ordinal probit") {
      Label = "Log Mu"
    } else {
      Label = "Log Mu"
    }

    # Population average component effects: Average effects and 95% intervals
    All_LogParam = extract(Stan_Out, pars = "mu")$mu
    All_LogParam = as.data.frame(All_LogParam)

    # 95% intervals
    Mu_CI_bounds <- apply(All_LogParam, 2,
                          function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
    LogParam_Results <- data.frame(Mean = round(colMeans(All_LogParam), digits = 3),
                                   CI_2.5 = round(Mu_CI_bounds[1,], digits = 3),
                                   CI_97.5 = round(Mu_CI_bounds[2,], digits = 3))
    # ID added for indexing purposes later on
    LogParam_Results$ID <- seq(from=1, to=length(LogParam_Results$Mean), by=1)

    if (Interact_terms) {
      
      # Create plot and table
      col = c("True" = "blue", "Bayes" = "red")
      plot1 <- ggplot(LogParam_Results) +
        geom_point(aes(x = Mean, y = ID), color = "red", size = 2) + 
        geom_errorbar(aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                      color = "black", width = 0.3) +
        labs(y = "Component, and Interactions", x = Label) +
        scale_y_continuous(breaks=LogParam_Results$ID, limits = c(0.6, length(LogParam_Results$Mean)+0.4),
                           labels = append(comps, Interactions)) +
        geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
        theme_minimal()

      row.names(LogParam_Results) = append(comps, Interactions)
      LogParam_Results <- LogParam_Results %>% select(-ID)

      # Study-specific component effects
      SSMu <- Model$Draws$SSMu
      SSMu_plots = list()
      SSMu_tables = list()
      for (c in append(comps, Interactions)) {
        # study-specific components, not including the interaction terms

        # Labeling the study specific effects to avoid duplicate names
        comps_nolabels = colnames(SSMu)
        for (s in unique(Study_Order)) {
          comps_nolabels = gsub(paste0("_", s, "\\."), "", comps_nolabels)
        }
        SSMu_c <- as.data.frame(SSMu[ , (c == comps_nolabels)])
        colnames(SSMu_c) = colnames(SSMu)[c == comps_nolabels]
        c = gsub("\\*", "\\\\*", c)
        names = gsub(paste0(c, "_"), "", colnames(SSMu_c))
        c = gsub("\\\\", "", c)

        CI_bounds <- apply(SSMu_c, 2,
                           function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
        SSMu_c_Results <- try(data.frame(Mean = round(colMeans(SSMu_c), digits = 3),
                                         CI_2.5 = round(CI_bounds[1,], digits = 3),
                                         CI_97.5 = round(CI_bounds[2,], digits = 3)))
        SSMu_c_Results$ID <- seq(from=1, to=length(SSMu_c_Results$Mean), by=1)
        #names = flatten(strsplit(names, split = "_"))
        #names = unlist(names[names != c])
        plot <- ggplot(SSMu_c_Results) +
          geom_point(aes(x = Mean, y = ID), color = "red", size = 2) +
          geom_errorbar(aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                        color = "black", width = 0.3) +
          labs(y = "Study", x = Label, title = paste0("Study-Specific Effect of Component \"", c, "\"")) +
          scale_y_continuous(breaks=SSMu_c_Results$ID, limits = c(0.5, length(SSMu_c_Results$Mean)+0.2),
                             labels = names) + geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
          geom_vline(xintercept = LogParam_Results[row.names(LogParam_Results) == c, ]$Mean, color = "red") +
          theme_minimal()
        SSMu_plots = rlist::list.append(SSMu_plots, plot)
        SSMu_c_Results <- SSMu_c_Results %>% select(-ID)
        if (length(names) != length(unique(names))) {
          duplicates <- names[duplicated(names)]
          dup_counts <- rep(0, length(duplicates))
          names(dup_counts) = duplicates
          for (i in 1:length(names)) {
            if (names[i] %in% duplicates) {
              dup_counts[names[i]] = dup_counts[names[i]] + 1
              names[i] = paste0(names[i], "_", dup_counts[names[i]])
            }
          }
        }
        row.names(SSMu_c_Results) = names
        SSMu_tables = rlist::list.append(SSMu_tables, SSMu_c_Results)
      }
      names(SSMu_plots) = comps
      names(SSMu_tables) = comps

    } else {

      col = c("True" = "blue", "Bayes" = "red")
      plot1 <- ggplot(LogParam_Results) +
        geom_point(aes(x = Mean, y = ID), color = "red", size = 2) + 
        geom_errorbar(aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                      color = "black", width = 0.3) +
        labs(y = "Components", x = Label) +
        scale_y_continuous(breaks=LogParam_Results$ID, limits = c(0.6, length(LogParam_Results$Mean)+0.4),
                           labels = comps) +
        geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
        theme_minimal()

      row.names(LogParam_Results) = comps
      LogParam_Results <- LogParam_Results %>% select(-ID)

      # Study-specific component effects
      SSMu <- Model$Draws$SSMu
      SSMu_plots = list()
      SSMu_tables = list()
      for (c in comps) {
        # study-specific components, not including the interaction terms
        names = colnames(SSMu)[grepl(c, colnames(SSMu))][!grepl("\\*", colnames(SSMu)[grepl(c, colnames(SSMu))])]
        SSMu_c <- SSMu[names]
        CI_bounds <- apply(SSMu_c, 2,
                           function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
        SSMu_c_Results <- data.frame(Mean = round(colMeans(SSMu_c), digits = 3),
                                     CI_2.5 = round(CI_bounds[1,], digits = 3),
                                     CI_97.5 = round(CI_bounds[2,], digits = 3))
        SSMu_c_Results$ID <- seq(from=1, to=length(SSMu_c_Results$Mean), by=1)
        names = flatten(strsplit(names, split = "_"))
        names = unlist(names[names != c])
        plot <- ggplot(SSMu_c_Results) +
          geom_point(aes(x = Mean, y = ID), color = "red", size = 2) +
          geom_errorbar(aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                        color = "black", width = 0.3) +
          labs(y = "Study", x = Label, title = paste0("Study-Specific Effect of Component \"", c, "\"")) +
          scale_y_continuous(breaks=SSMu_c_Results$ID, limits = c(0.5, length(SSMu_c_Results$Mean)+0.2),
                             labels = names) + geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
          geom_vline(xintercept = LogParam_Results[row.names(LogParam_Results) == c, ]$Mean, color = "red") +
          theme_minimal()
        SSMu_plots = rlist::list.append(SSMu_plots, plot)
        SSMu_c_Results <- SSMu_c_Results %>% select(-ID)
        if (length(names) != length(unique(names))) {
          duplicates <- names[duplicated(names)]
          dup_counts <- rep(0, length(duplicates))
          names(dup_counts) = duplicates
          for (i in 1:length(names)) {
            if (names[i] %in% duplicates) {
              dup_counts[names[i]] = dup_counts[names[i]] + 1
              names[i] = paste0(names[i], "_", dup_counts[names[i]])
            }
          }
        }
        row.names(SSMu_c_Results) = names
        SSMu_tables = rlist::list.append(SSMu_tables, SSMu_c_Results)
      }
      names(SSMu_plots) = comps
      names(SSMu_tables) = comps
    
    }

    return(list(Table = LogParam_Results, plot = plot1, SSMu_tables = SSMu_tables,
                SSMu_plots = SSMu_plots))

  }

  # Produces tables and plots of absolute treatment outcome estimates
  Treatment_Results = function(Model) {

    Stan_Out = Model$Stan_Out
    Study_Order = Model$Obj_For_STAN$Study_Order
    comps = Model$comps
    all_trts = Model$all_trts
    prim_trts = Model$prim_trts
    type = Model$type
    Data = Model$Data

    # Creating Conjugate_2 variable, that corresponds to the power of the study
    # to discern a significant treatment effect
    if (type == "continuous") {
      Data$Conjugate_2 = 1/Data$Conjugate
      Label = "Outcome"
    } else if (type=="logodds" | type=="binomial") {
      Data$Conjugate_2 = Data$Conjugate
      for (i in length(Type_Indicator)) {
        if (Type_Indicator[i] == 0) {
          Data$Conjugate_2[i] = 1/(Data$Conjugate[i])
        } else {
          Data$Conjugate_2[i] = Data$Conjugate[i]
        }
      }
      Label = "Log Odds"
    } else if (type == "binomial" | type == "binomial cloglog") {
      Label = "Log Odds"
      Data$Conjugate_2 = Data$Conjugate
    } else if (type == "count") {
      Label = "Log Lambda"
      Data$Conjugate_2 = Data$Conjugate
    } else if (type == "negative binomial") {
      Label = "Log Mu"
      Data$Conjugate_2 = Data$Conjugate
    } else if (type == "ordinal probit") {
      Label = "Log Mu"
      Data$Conjugate_2 = rowSums(Data[Outcome_Names])
    } else {
      Label = "Log Mu"
      Data$Conjugate_2 = Data$Conjugate
    }
    Data$Conjugate_2 = Data$Conjugate_2*(15/max(Data$Conjugate_2))

    # Averages and 95% intervals for Treatment effects
    All_TrtEfx = extract(Stan_Out, pars = "Trt_Effects")$Trt_Effects
    All_TrtEfx = as.data.frame(All_TrtEfx)
    colnames(All_TrtEfx) = all_trts

    TrtEfx_CI_bounds <- apply(All_TrtEfx, 2,
                              function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
    TrtEfx_Results <- data.frame(Mean = round(colMeans(All_TrtEfx), digits = 3),
                                 CI_2.5 = round(TrtEfx_CI_bounds[1,], digits = 3),
                                 CI_97.5 = round(TrtEfx_CI_bounds[2,], digits = 3))

    TrtEfx_Results$ID = seq(1, from=1, to = length(TrtEfx_Results$Mean))

    # Creating plot and table of treatment effect estimates
    col = c("True" = "blue", "Bayes" = "red")
    plot1 <- ggplot(TrtEfx_Results) +
      geom_point(aes(y = ID, x = Mean), color = "red", size = 2) + 
      geom_errorbar(aes(y = ID, x = Mean, xmin = CI_2.5, xmax = CI_97.5),
                    color = "black", width = 0.2)  +
      geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
      labs(y = "Treatments", x = Label) +
      scale_y_continuous(breaks=TrtEfx_Results$ID, labels = all_trts) +
      theme_minimal()

    row.names(TrtEfx_Results) = all_trts
    TrtEfx_Results <- TrtEfx_Results %>% select(-ID)

    # Study-specific treatment effects
    SSTrtEfx <- Model$Draws$SSTrt_Effects
    SSTrtEfx_plots = list()
    SSTrtEfx_tables = list()
    Conjugate_2 = list()
    for (t in prim_trts) {

      # study-specific treatment effect
      trts_nolabels = colnames(SSTrtEfx)
      for (s in unique(Study_Order)) {
        trts_nolabels = gsub(paste0("_", s, "\\."), "", trts_nolabels)
      }
      SSTrtEfx_t <- as.data.frame(SSTrtEfx[ , (t == trts_nolabels)])
      colnames(SSTrtEfx_t) = colnames(SSTrtEfx)[t == trts_nolabels]
      t = gsub("\\+", "\\\\+", t)
      names = gsub(paste0(t, "_"), "", colnames(SSTrtEfx_t))
      t = gsub("\\\\", "", t)

      CI_bounds <- apply(SSTrtEfx_t, 2,
                         function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
      SSTrtEfx_t_Results <- data.frame(Mean = round(colMeans(SSTrtEfx_t), digits = 3),
                                       CI_2.5 = round(CI_bounds[1,], digits = 3),
                                       CI_97.5 = round(CI_bounds[2,], digits = 3))

      SSTrtEfx_t_Results$ID <- seq(from=1, to=length(SSTrtEfx_t_Results$Mean), by=1)
      
      # Obtaining observed outcomes from the data provided, on the scale used by the "type"
      if (type != "ordinal probit") {
        
        Data_t <- Data[Old_Study_Trts == t, ]
        Conjugate_2 <- rlist::list.append(Conjugate_2, Data[Old_Study_Trts == t, ]$Conjugate_2)
        Conjugate_2[[length(Conjugate_2)]] = Conjugate_2[[length(Conjugate_2)]]*(15/max(Conjugate_2[[length(Conjugate_2)]]))
        Data_t$ID = 1:nrow(Data_t)
        if (type == "continuous") {
          Data_t$Outcome = Data_t$Outcome
        } else if (type=="logodds" | type=="binomial") {
          Data_t$type_ind = Type_Indicator[Old_Study_Trts == t]
          for (i in 1:nrow(Data_t)) {
            if (Data_t$type_ind[i] == 1) {
              Data_t$Outcome[i] = log((Data_t$Outcome[i]/Data_t$Conjugate[i]) /
                                        (1 - (Data_t$Outcome[i]/Data_t$Conjugate[i])))
            }
          }
        } else if (type=="binomial cloglog") {
          Data_t$Outcome = log((Data_t$Outcome/Data_t$Conjugate) /
                                 (1 - (Data_t$Outcome/Data_t$Conjugate)))
        } else if (type=="count" | type=="negative binomial") {
          Data_t$Outcome = log(Data_t$Outcome) - log(Data_t$Conjugate)
        }
        
        ForPlot <- Data_t
        ForPlot <- ForPlot %>% mutate(Observed = Outcome) %>% select(-Outcome, -ID)
        
        ForPlot <- cbind(SSTrtEfx_t_Results, ForPlot)
        ForPlot <- ForPlot %>% mutate(Estimate = Mean) %>% select(-Mean)
        ForPlot <- ForPlot %>%
          pivot_longer(cols = c("Estimate", "Observed"), values_to = "Y", names_to = "Group")
        cols <- c("Estimate" = "red", "Observed" = "purple")
        
        plot <- ggplot(ForPlot, aes(x = Y, y = ID)) +
          geom_point(data = Data_t, aes(x = Outcome, y = ID), color = "purple",
                     alpha = 0.2, shape = 15, size = Conjugate_2[[length(Conjugate_2)]]) +
          geom_errorbar(data = SSTrtEfx_t_Results, 
                        aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                        color = "black", width = 0.3) +
          geom_point(aes(color = Group)) +
          scale_colour_manual(values = cols) +
          labs(y = "Study", x = Label, title = paste0("Study-Specific Outcome of Treatment \"", t, "\"")) +
          scale_y_continuous(breaks=SSTrtEfx_t_Results$ID, limits = c(0.5, length(SSTrtEfx_t_Results$Mean)+0.5),
                             labels = names) + geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
          geom_vline(xintercept = TrtEfx_Results[row.names(TrtEfx_Results) == t, ]$Mean, color = "red") +
          theme_minimal()
        
      } else {
        
        cols <- c("Estimate" = "red")
        plot <- ggplot(SSTrtEfx_t_Results) +
          geom_errorbar(data = SSTrtEfx_t_Results, 
                        aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                        color = "black", width = 0.3) +
          geom_point(aes(color = Group)) +
          scale_colour_manual(values = cols) +
          labs(y = "Study", x = Label, title = paste0("Study-Specific Outcome of Treatment \"", t, "\"")) +
          scale_y_continuous(breaks=SSTrtEfx_t_Results$ID, limits = c(0.5, length(SSTrtEfx_t_Results$Mean)+0.5),
                             labels = names) + geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
          geom_vline(xintercept = TrtEfx_Results[row.names(TrtEfx_Results) == t, ]$Mean, color = "red") +
          theme_minimal()
        
      }

      SSTrtEfx_plots = rlist::list.append(SSTrtEfx_plots, plot)
      SSTrtEfx_t_Results <- SSTrtEfx_t_Results %>% select(-ID)
      if (length(names) != length(unique(names))) {
        duplicates <- names[duplicated(names)]
        dup_counts <- rep(0, length(duplicates))
        names(dup_counts) = duplicates
        for (i in 1:length(names)) {
          if (names[i] %in% duplicates) {
            dup_counts[names[i]] = dup_counts[names[i]] + 1
            names[i] = paste0(names[i], "_", dup_counts[names[i]])
          }
        }
      }
      row.names(SSTrtEfx_t_Results) = names
      SSTrtEfx_tables = rlist::list.append(SSTrtEfx_tables, SSTrtEfx_t_Results)
      
    }

    names(SSTrtEfx_plots) = prim_trts
    names(SSTrtEfx_tables) = prim_trts

    return(list(Table = TrtEfx_Results, plot = plot1,
                SSTrtEfx_tables = SSTrtEfx_tables, SSTrtEfx_plots = SSTrtEfx_plots))

  }

  # Produces tables and plots of relative treatment effect estimates
  Rel_Treatment_Efx = function(Model) {

    Stan_Out = Model$Stan_Out
    Study_Order = Model$Obj_For_STAN$Study_Order
    comps = Model$comps
    all_trts = Model$all_trts
    prim_trts = Model$prim_trts
    type = Model$type
    Data = Model$Data
    Rel_Trt_Efx = Model$Draws$Rel_Trt_Efx

    # Creating Conjugate_2 variable, that corresponds to the power of the study
    # to discern a significant treatment effect
    if (type == "continuous") {
      Label = "Outcome"
    } else if (type=="logodds" | type=="binomial") {
      Label = "Log Odds"
    } else if (type == "binomial" | type == "binomial cloglog") {
      Label = "Log Odds"
    } else if (type == "count") {
      Label = "Log Lambda"
    } else if (type == "negative binomial") {
      Label = "Log Mu"
    } else if (type == "ordinal probit") {
      Label = "Log Mu"
    } else {
      Label = "Log Mu"
    }
    
    TrtEfx_CI_bounds <- apply(Rel_Trt_Efx, 2,
                              function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
    TrtEfx_Results <- data.frame(Mean = round(colMeans(Rel_Trt_Efx), digits = 3),
                                 CI_2.5 = round(TrtEfx_CI_bounds[1,], digits = 3),
                                 CI_97.5 = round(TrtEfx_CI_bounds[2,], digits = 3))

    TrtEfx_Results$ID = seq(1, from=1, to = length(TrtEfx_Results$Mean))

    # Creating plot and table of treatment effect estimates
    col = c("True" = "blue", "Bayes" = "red")
    plot <- ggplot(TrtEfx_Results) +
      geom_point(aes(y = ID, x = Mean), color = "red", size = 2) + 
      geom_errorbar(aes(y = ID, x = Mean, xmin = CI_2.5, xmax = CI_97.5),
                    color = "black", width = 0.2)  +
      geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
      labs(y = "Treatments", x = Label) +
      scale_y_continuous(breaks=TrtEfx_Results$ID, labels = all_trts) +
      theme_minimal()

    row.names(TrtEfx_Results) = all_trts
    TrtEfx_Results <- TrtEfx_Results %>% select(-ID)

    return(list(Table = TrtEfx_Results, plot = plot))

  }

  # Calculates DIC value
  DIC = function(Model) {
    
    Stan_Out = Model$Stan_Out
    Comp_Count = Model$Obj_For_STAN$Comp_Count
    Selector = Model$Obj_For_STAN$Selector
    Num_Comp = Model$Obj_For_STAN$Num_Comp
    Data = Model$Obj_For_STAN$Data
    X = Model$X
    M = Model$Obj_For_STAN$M
    N = Model$Obj_For_STAN$N
    J = Model$Obj_For_STAN$J
    type = Model$type
    
    All_LogParam = extract(Stan_Out, pars = "mu")$mu
    All_LogParam = as.data.frame(All_LogParam)
    All_Sigma = as.data.frame(extract(Stan_Out, pars = "sigma")$sigma)
    colnames(All_Sigma) = c("Sigma")
    beta_cont = as.matrix(Model$Draws$Beta_cont)
    beta_cat = Model$Draws$Beta_cat
    
    # log pdf function for the prior distribution on the between study variance
    prior_lpdf <- function(Sigma, B) {
      if (sig_prior_dist == 1) {
        return(dunif(Sigma, 0, B))
      } else if (sig_prior_dist == 2) {
        return(dnorm(Sigma, 0, B))
      } else if (sig_prior_dist == 3) {
        return(dexp(Sigma, B))
      } else if (sig_prior_dist == 4) {
        return(dcauchy(Sigma, 0, B))
      }
    }
    
    # Helper function invloved in calculating log pdf contribution of meta regression
    X_lpdf_add <- function(n) {
      X_cont_lpd = 0
      X_cat_lpd = 0
      if (TRUE %in% is.na(X_cont_names)) {
        X_cont_lpd = 0
      } else {
        X_cont_lpd = sum(X[n, ]*colMeans(beta_cont))
      }
      if (TRUE %in% is.na(X_cat_names)) {
        X_cat_lpd = 0
      } else {
        for (i in 1:length(X_cat_list)) {
          X_cat_lpd = X_cat_lpd + sum(X_cat_list[[i]][n, ]*colMeans(beta_cat[[i]]))
        }
      }
      return(X_cont_lpd + X_cat_lpd)
    }
    
    # Contributions to likelihood thats the same no matter the type of outcome
    # deviation of study specific Mu_j around global average Mu with sd sigma
    total = 0
    if (!fixed_efx) {

      total = total + log(prior_lpdf(mean(All_Sigma$Sigma), Model$Prior_Params$B))
      
      for (j in 1:J) {
        for (k in 1:Num_Comp[j]) {
          if (base_fixed_efx==0 & Selector[Comp_Count[j] + k]==1) {
            total = total + log(dnorm(colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)[Comp_Count[j] + k],
                                      colMeans(All_LogParam)[1],
                                      mean(All_Sigma$Sigma)))
          } else if (base_fixed_efx==1 & Selector[Comp_Count[j] + k]==1) {
            total = total
          } else if (Selector[Comp_Count[j] + k]>1) {
            total = total + log(dnorm(colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)[Comp_Count[j] + k],
                                      colMeans(All_LogParam)[Selector[Comp_Count[j] + k]],
                                      mean(All_Sigma$Sigma)))
          } 
        }
      }
      
    } else {

      for (j in 1:J) {
        for (k in 1:Num_Comp[j]) {
          if (base_fixed_efx==0 & Selector[Comp_Count[j] + k]==1) {
            total = total + log(dnorm(colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)[Comp_Count[j] + k],
                                      colMeans(All_LogParam)[1],
                                      mean(All_Sigma$Sigma)))
          } else if (base_fixed_efx==1 & Selector[Comp_Count[j] + k]==1) {
            total = total
          } else if (Selector[Comp_Count[j] + k]>1) {
            total = total
          }
        }
      }

    }

    if (!base_fixed_efx | !fixed_efx) {
      total = total + log(prior_lpdf(mean(All_Sigma$Sigma), Model$Prior_Params$B))
    } else {
      total = total
    }
    
    #contributions of beta and mu priors to loglikelihood
    total = total +
      sum(log(dnorm(colMeans(All_LogParam), 0, Model$Prior_Params$mu_sd_prior)))
      
    
    if (TRUE %in% !is.na(beta_cont)) {
      total = total +
        sum(log(dnorm(colMeans(beta_cont), 0, Model$Prior_Params$mu_sd_prior)))
    }
    if (TRUE %in% !is.na(beta_cat)) {
      for (i in 1:length(beta_cat)) {
        total = total +
          sum(log(dnorm(colMeans(beta_cat[[i]]), 0, Model$Prior_Params$mu_sd_prior)))
      }
    }
    
    #contributions of data model to loglikelihood
    if (type == "continuous") {

      for (n in 1:nrow(Data)){

        total = total + log(dnorm(0, 0, Data$Conjugate[n])) -
            (Data$Outcome[n] - sum(M[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j) -
                                     N[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)) -
               X_lpdf_add(n))^2/(2*(Data$Conjugate[n])^2)

      }

    } else if (type=="logodds" | type=="binomial") {
      
      for (n in 1:nrow(Data)){
        if (Type_Indicator[n] == 0) {
          total = total + log(dnorm(0, 0, Data$Conjugate[n])) -
            (Data$Outcome[n] - sum(M[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j) -
                                     N[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)) -
               X_lpdf_add(n))^2/(2*(Data$Conjugate[n])^2)
        } else if (Type_Indicator[n] == 1) {
          total = total + log(dbinom(Data$Outcome[n], Data$Conjugate[n], 1 / (1 + exp(
            -sum(M[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j) -
                   N[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)) -
              X_lpdf_add(n) ))
          ))
        }
      }
      
    } else if (type == "count") {
      
      for (n in 1:nrow(Data)){
        lambda = exp(sum(M[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j) -
                           N[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)) +
                       log(Data$Conjugate[n]) + X_lpdf_add(n) )
        total = total + Data$Outcome[n]*log(lambda) - lambda - lfactorial(Data$Outcome[n])
      }
      
    } else if (type == "negative binomial") {
      
      mu_j = colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)
      expLbeta = mean(exp(extract(Stan_Out, pars = "Lbeta")$Lbeta))
      
      for (n in 1:nrow(Data)) {
        total = total + dnbinom(Data$Outcome[n], size = expLbeta,
                                mu = exp(sum((M[n, ] - N[n, ])*mu_j) +
                                     log(Data$Conjugate[n]) + X_lpdf_add(n) ),
                                log = TRUE)
      }
      
    } else if (type == "binomial cloglog") {
      
      for (n in 1:nrow(Data)){
        
        total = total + log(dbinom(Data$Outcome[n], Data$Conjugate[n],
                                   1 - exp(-exp(sum(M[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j) -
                                                      N[n, ]*colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)) +
                                                  X_lpdf_add(n)))
        ))
        
      }
      
    } else if (type == "ordinal probit") {
      
      Ord_Counts = as.matrix(Data[Outcome_Names])
      K = length(Outcome_Names)
      cuts = colMeans(extract(Stan_Out, pars = "cuts")$cuts)
      mu_j = colMeans(extract(Stan_Out, pars = "mu_j")$mu_j)
      
      for (n in 1:nrow(Data)) {
        
        for (k in 1:K) {
          
          if (k == 1) {
            
            total = total + Ord_Counts[n, k]*(1 - pnorm(sum((M[n, ] - N[n, ])*mu_j) +
                                      log(Data$Conjugate[n]) + X_lpdf_add(n) - cuts[1],
                                      sd = 1, lower.tail = TRUE, log.p = TRUE))
            
          } else if (k>1 & k<K) {
            
          total = total + Ord_Counts[n, k]*(pnorm(sum((M[n, ] - N[n, ])*mu_j) +
                               log(Data$Conjugate[n]) + X_lpdf_add(n) - cuts[k-1],
                               sd = 1, lower.tail = TRUE, log.p = TRUE) -
                          pnorm(sum((M[n, ] - N[n, ])*mu_j) +
                               log(Data$Conjugate[n]) + X_lpdf_add(n) - cuts[k],
                               sd = 1, lower.tail = TRUE, log.p = TRUE))
          
          } else if (k == K) {
          
            total = total + Ord_Counts[n, k]*(pnorm(sum((M[n, ] - N[n, ])*mu_j) +
                                  log(Data$Conjugate[n]) + X_lpdf_add(n) - cuts[K-1],
                                  sd = 1, lower.tail = TRUE, log.p = TRUE))
            
          }
            
        }
        
      }
      
    }
    
    
    log_lik = extract(Stan_Out, pars = "log_lik")$log_lik
    
    DIC = 2*mean(-2*log_lik) + 2*total
    
    return(DIC)
    
  }
  

  # Then call the previous functions to run model and obtain result
  Design <- Create_Design(Study_Trts, Study_Refs, Study_Order, Data)

  Obj_For_STAN = Stan_Helpers(Design, type, comp_priors)

  if (!is.na(baseline)) {
    Corrected_Obj = Corrections(Obj_For_STAN)
  } else {
    Corrected_Obj = Obj_For_STAN
  }

  Model = Run_Model(Corrected_Obj, Prior_Params, type = type, stan_settings = stan_settings)
  
  component_efxs <- Component_Results(Model)
  
  treatment_efxs <- Treatment_Results(Model)

  rel_treatment_efx <- Rel_Treatment_Efx(Model)

  dic <- DIC(Model)


  # Collect regression coefficient means and CIs into dataframe (continuous covariates)
  means = c()
  CI_2.5 = c()
  CI_97.5 = c()
  if (TRUE %in% !is.na(Model$Draws$Beta_cont)) {
    for (i in 1:ncol(Model$Draws$Beta_cont)) {
      means = append(means, mean(Model$Draws$Beta_cont[ ,i]))
      CI_2.5 = append(CI_2.5, quantile(Model$Draws$Beta_cont[ ,i], probs = 0.025))
      CI_97.5 = append(CI_97.5, quantile(Model$Draws$Beta_cont[ ,i], probs = 0.975))
    }
    Beta_cont_Table <- data.frame(Mean = means, CI_2.5 = CI_2.5, CI_97.5 = CI_97.5)
    row.names(Beta_cont_Table) = X_cont_names
  } else {
    Beta_cont_Table <- data.frame(Mean = NA, CI_2.5 = NA, CI_97.5 = NA)
  }

  # Collect regression coefficient means and CIs into dataframe (categorical covariates)
  Beta_cat_Tables <- list()
  means = c()
  CI_2.5 = c()
  CI_97.5 = c()
  if (TRUE %in% !is.na(Model$Draws$Beta_cat)) {
    for (i in 1:length(Model$Draws$Beta_cat)) {
      for (j in 1:ncol(Model$Draws$Beta_cat[[i]])) {
        means = append(means, mean(Model$Draws$Beta_cat[[i]][, j]))
        CI_2.5 = append(CI_2.5, quantile(Model$Draws$Beta_cat[[i]][ ,j], probs = 0.025))
        CI_97.5 = append(CI_97.5, quantile(Model$Draws$Beta_cat[[i]][ ,j], probs = 0.975))
      }
      beta_cat_table <- data.frame(Mean = means, CI_2.5 = CI_2.5, CI_97.5 = CI_97.5)
      row.names(beta_cat_table) <- cat_names[[i]][2:length(cat_names[[i]])]
      Beta_cat_Tables <- rlist::list.append(Beta_cat_Tables, beta_cat_table)
    }
    names(Beta_cat_Tables) = X_cat_names
  } else {
    Beta_cat_Table <- data.frame(Mean = NA, CI_2.5 = NA, CI_97.5 = NA)
  }

  # Table for between study variance estimate and 95% confidence interval
  if (!fixed_efx | !base_fixed_efx) {
    Sigma_Table <- data.frame(Mean = mean(Model$Draws$Sigma[,1]),
                              CI_2.5 = quantile(Model$Draws$Sigma[,1], probs = 0.025),
                              CI_97.5 = quantile(Model$Draws$Sigma[,1], probs = 0.975))
    row.names(Sigma_Table) = "Sigma"
  } else {
    Sigma_Table = NA
  }

  Settings = list(Data = Data, Study_Trts = Study_Trts,
                  Study_Refs = Study_Refs, Study_Order = Study_Order,
                  type = type, Type_Indicator = Type_Indicator,
                  suppress_Int = suppress_Int, X_cont_names=X_cont_names,
                  Prior_Params = Prior_Params, X_cat_names=X_cat_names,
                  comp_priors = comp_priors, fixed_efx = fixed_efx,
                  Interact_terms = Interact_terms, sig_prior_dist = sig_prior_dist,
                  baseline = baseline,
                  Outcome_Names = Outcome_Names, base_fixed_efx = base_fixed_efx,
                  base_interact = base_interact,
                  stan_settings = list(chains = 4, warmup = 10000, iter = 20000,
                                      thin = 1, seed = 123, cores = 4,
                                      control = list(adapt_delta = 0.9)),
                  Old_Int = Obj_For_STAN$Old_Int, New_Int = Corrected_Obj$New_Int)
  
  return(list(component_efxs = component_efxs$Table,
              component_efxs_plot = component_efxs$plot,
              abs_trt_outcome = treatment_efxs$Table,
              abs_trt_outcome_plot = treatment_efxs$plot,
              rel_trt_efx = rel_treatment_efx$Table,
              rel_trt_efx_plot = rel_treatment_efx$plot,
              SSCompEfxs_tables = component_efxs$SSMu_tables,
              SSCompEfxs_plots = component_efxs$SSMu_plots,
              SSTrtEfxs_tables = treatment_efxs$SSTrtEfx_tables,
              SSTrtEfxs_plots = treatment_efxs$SSTrtEfx_plots,
              dic = dic, baseline = baseline,
              Interact_terms = Interact_terms, base_interact = base_interact,
              X_cont_names = X_cont_names, X_cat_names = X_cat_names,
              Draws = Model$Draws, Sigma_Table = Sigma_Table,
              Beta_cont_Table = Beta_cont_Table,
              Beta_cat_Tables = Beta_cat_Tables, Model = Model,
              Design = Design, Settings = Settings,
              stan_settings = stan_settings))

}

Relative_Efx = function(bcnma, treatments, relative_to) {
  
  # Remove () characters and spaces around plus signs, as they break code
  treatments = gsub("[()]", "", treatments)
  relative_to = gsub("[()]", "", relative_to)
  treatments = gsub("\\s*\\+\\s*", "+", treatments)
  relative_to = gsub("\\s*\\+\\s*", "+", relative_to)
  
  # Extract relevant objects from Split_Design
  Study_Trts = bcnma$Design$Study_Trts
  Study_Refs = bcnma$Design$Study_Refs
  All_Trts = append(Study_Trts, na.omit(Study_Refs))
  Interact_terms = bcnma$Interact_terms
  base_interact = bcnma$base_interact
  baseline = bcnma$baseline
  comps = bcnma$Model$comps
  Interactions = bcnma$Model$Interactions
  
  # Get components and interactions
  if (Interact_terms | base_interact) {
    comps_inter = c(comps, Interactions)
  } else {
    comps_inter = extract_comps(All_Trts)$Components
  }
  
  # M and N matrices for selecting correct population average component effects
  # M is for primary treatments, N is for selecting reference treatments
  M = matrix(c(0), nrow = length(treatments), ncol = length(comps_inter))
  N = matrix(c(0), nrow = length(treatments), ncol = length(comps_inter))
  for (i in 1:length(treatments)) {
    v = rep(FALSE, length(comps_inter))
    if (Interact_terms | base_interact) {
      
      trt_interact = extract_comps(treatments[i])$Interactions
      
      if (!base_interact & !is.null(trt_interact)) {
        # Remove baseline interactions from trt_interact
        for_Removal = c()
        for (j in 1:length(trt_interact)) {
          parts = strsplit(trt_interact[j], split="\\*")[[1]]
          if (baseline %in% parts) {
            for_Removal = append(for_Removal, j)
          }
        }
        if (!is.null(for_Removal)) {
          trt_interact = trt_interact[-for_Removal]
        }
      }
      
      if (is.null(trt_interact)) {
        parts = extract_comps(treatments[i])$Components
      } else {
        parts = c(extract_comps(treatments[i])$Components, trt_interact)
      }
      
    } else {
      parts = extract_comps(treatments[i])$Components
    }
    # Make sure order of components in interaction is consistent
    
    for (j in 1:length(parts)) {
      if (length(str_split(parts[j], "\\*")[[1]])>1) {
        swapped = paste0(str_split(parts[j], "\\*")[[1]][2], "*",
                         str_split(parts[j], "\\*")[[1]][1])
      } else {
        swapped = FALSE
      }
      v = v | (parts[j] == comps_inter) | (swapped == comps_inter)
    }
    M[i, ] = v
  }
  for (i in 1:length(relative_to)) {
    v = rep(FALSE, length(comps_inter))
    if (Interact_terms) {
      parts = c(extract_comps(relative_to[i])$Components,
                extract_comps(relative_to[i])$Interactions)
    } else {
      parts = extract_comps(relative_to[i])$Components
    }
    for (j in 1:length(parts)) {
      v = v | (parts[j] == comps_inter)
    }
    N[i, ] = v
  }
  
  All_Relative_Efx = (M - N)%*%t(as.matrix(bcnma$Draws$Mu))
  
  Results = data.frame(Treatments = treatments, Relative_to = relative_to)
  Results$Estimate = rowMeans(All_Relative_Efx)
  Results$CI_2.5 = apply(All_Relative_Efx, 1, function(x) {return(quantile(x, 0.025))})
  Results$CI_97.5 = apply(All_Relative_Efx, 1, function(x) {return(quantile(x, 0.975))})
  
  return(Results)
  
}

sucra <- function(bcnma, lower = "worse") {
  
  Model = bcnma$Model
  
  if (lower %in% c("worse", "better")) {
    
    # Calculates SUCRA value for component effects
    Component_SUCRA = function(Model, lower) {
      
      comps = Model$comps
      T = Model$Obj_For_STAN$T
      c = Model$Obj_For_STAN$c
      
      All_LogParam = bcnma$Draws$Mu
      
      Prob_Ranks = data.frame(matrix(c(0), ncol = c, nrow = c, byrow = TRUE))
      colnames(Prob_Ranks) = comps
      Order = matrix(c(0), nrow = nrow(All_LogParam), ncol = c)
      if (lower == "worse") {
        for (k in 1:nrow(All_LogParam)) {
          Order[k, ] = order(as.numeric(All_LogParam[k, 1:c]), decreasing = TRUE)
        }
      } else if (lower == "better") {
        for (k in 1:nrow(All_LogParam)) {
          Order[k, ] = order(as.numeric(All_LogParam[k, 1:c]), decreasing = FALSE)
        }
      }
      for (i in 1:(c)) {
        v = c()
        for (j in 1:(c)) {
          v[j] = sum(Order[, j]==i)/length(Order[, j])
        }
        for (j in 1:(c)) {
          v[j] = sum(v[1:j])/sum(v)
        }
        Prob_Ranks[, i] = v
      }
      SUCRA = data.frame(Comp = comps, SUCRA = rep(0, c))
      for (i in 1:(c)) {
        SUCRA$SUCRA[i] = round(sum(Prob_Ranks[1:(c-1), i])/(c-1), digits = 3)
      }
      plot <- ggplot(SUCRA) + geom_col(aes(x = SUCRA, y = reorder(Comp, SUCRA),
                                           fill = Comp), width = 0.6) +
        labs(x = "SUCRA", y = "Component", title = "Component Effect Ranks") +
        theme_minimal()
      
      SUCRA = SUCRA %>% arrange(desc(SUCRA))
      
      return(list(plot = plot, Table = SUCRA))
      
    }
    # Calculates SUCRA value for treatment effects
    Treatment_SUCRA = function(Model, lower) {
      
      all_trts = Model$all_trts
      T = Model$Obj_For_STAN$T
      c = Model$Obj_For_STAN$c
      
      Trt_Effects = bcnma$Draws$Rel_Trt_Efx
      #colnames(All_TrtEfx) = all_trts
      
      # Bayesian
      Prob_Ranks = data.frame(matrix(c(0), ncol = T, nrow = T, byrow = TRUE))
      colnames(Prob_Ranks) = all_trts
      Order = matrix(c(0), nrow = nrow(Trt_Effects), ncol = T)
      if (lower == "worse") {
        for (k in 1:nrow(Trt_Effects)) {
          Order[k, ] = order(as.numeric(Trt_Effects[k, ]), decreasing = TRUE)
        }
      } else if (lower == "better") {
        for (k in 1:nrow(Trt_Effects)) {
          Order[k, ] = order(as.numeric(Trt_Effects[k, ]), decreasing = FALSE)
        }
      }
      
      for (i in 1:(T)) {
        v = c()
        for (j in 1:(T)) {
          v[j] = sum(Order[, j]==i)/length(Order[, j])
        }
        for (j in 1:(T)) {
          v[j] = sum(v[1:j])/sum(v)
        }
        Prob_Ranks[, i] = v
      }
      Bayes_SUCRA = data.frame(Trt = all_trts, SUCRA = rep(0, T))
      for (i in 1:(T)) {
        Bayes_SUCRA$SUCRA[i] = round(sum(Prob_Ranks[1:(T-1), i])/(T-1), digits = 3)
      }
      
      plot <- ggplot(Bayes_SUCRA, aes(x = SUCRA, y = reorder(Trt, SUCRA),
                                      fill = Trt)) +
        geom_col(width = 0.6) +
        labs(x = "SUCRA", y = "Treatment", title = "Treatment Effect Ranks") +
        theme_minimal()
      
      Bayes_SUCRA = Bayes_SUCRA %>% arrange(desc(SUCRA))
      return(list(plot = plot, Table = Bayes_SUCRA))
      
    }
    
    treatment = Treatment_SUCRA(Model, lower = lower)
    component = Component_SUCRA(Model, lower = lower)
    
  } else {
    return("ERROR: parameter \"lower\" must be either \"worse\" or
           \"better\". ")
  }
  
  return(list( treatment = treatment$Table, treatment_plot = treatment$plot,
               component = component$Table, component_plot = component$plot))
  
}

network <- function(Study_Trts, Study_Refs, Study_Order, Data, type) {

  # Creating Conjugate variable, that corresponds to the power of the study
  # to discern a significant treatment effect
  if (type == "logodds" | type == "continuous") {
    Data$Conjugate = 1/(Data$Conjugate)
  } else if (type == "binomial" | type == "binomial cloglog") {
    Data$Conjugate = Data$Conjugate
  } else if (type == "count" | type == "negative binomial") {
    Data$Conjugate = Data$Conjugate
  } else {
    Data$Conjugate = Data$Conjugate
  }

  # Find edges between treatments compared to each other
  Edges = data.frame(from = c(), to = c())
  for (s in Study_Order) {

    Trts = Study_Trts[Study_Order == s]

    to = from = c()
    if (length(Trts) > 1) {
      for (i in 1:(length(Trts)-1)) {
        from = append(from, rep(Trts[i], (length(Trts) - i)))
        to = append(to, Trts[(i+1):length(Trts)])
      }
    } else {
      from = Trts[1]
      to = Trts[1]
    }
    Edges = rbind(Edges,
                  data.frame(Source = from, Target = to))
  }

  # Create the network plot
  simple <- simpleNetwork(Edges)

  # Obtain treatments and components of the treatments
  all_trts = unique(Study_Trts)
  comps = paste(all_trts, collapse = "+")
  comps = unique(strsplit(comps, split="\\+")[[1]][
    strsplit(comps, split="\\+")[[1]]!="\\+" ])

  # Find counts of each component across all treatments
  Input = list()
  for (c in comps) {
    k = 1
    counts = c()
    for (t in append(Study_Trts, Study_Refs)) {
      if (c %in% strsplit(t, split="\\+")[[1]]) {
        counts = append(counts, k)
      }
      k = k+1
    }
    Input = rlist::list.append(Input, counts)
  }
  # Create upset plot
  names(Input) = comps
  upset_plot <- upset(fromList(Input),
                      nintersects = 40,
                      nsets = 6,
                      order.by = "freq",
                      decreasing = T,
                      mb.ratio = c(0.6, 0.4),
                      number.angles = 0,
                      text.scale = 1.5,
                      point.size = 2.8,
                      line.size = 1
  )

  # Create another network plot, with edges weighted by conjugate variable
  Edges = data.frame(from = c(), to = c())
  sizes = c()
  for (s in unique(Study_Order)) {

    Trts_p = Study_Trts[Study_Order == s]
    Trts_r = Study_Refs[Study_Order == s]

    if (!(TRUE %in% is.na(Trts_r))) {
      to = from = c()
      for (i in 1:length(Trts_r)) {
        from = append(from, Trts_r[i])
        to = append(to, Trts_p[i])
        sizes = append(sizes, 5*Data[Study_Order == s, ]$Conjugate[i] /
                         max(Data[Study_Order == s, ]$Conjugate))
      }
      Edges = rbind(Edges, data.frame(Source = from, Target = to))
    } else {
      to = from = c()
      for (i in 1:length(Trts_r)) {
        if (!is.na(Trts_r[i])) {
          from = append(from, Trts_r[i])
          to = append(to, Trts_p[i])
          sizes = append(sizes, 5*Data[Study_Order == s, ]$Conjugate[i] /
                           max(Data[Study_Order == s, ]$Conjugate))
          # NEED TO DEFINE CONJUGATE CORRECTLY (BASED ON TYPE)
        } else {
          from = append(from, rep(Trts_p[i],
                        length(unique(append(Trts_r, Trts_p))[
                          unique(append(Trts_r, Trts_p))!=Trts_p[i]])))
          to = append(to, unique(append(Trts_r, Trts_p))[
            unique(append(Trts_r, Trts_p))!=Trts_p[i]])
          sizes = append(sizes, 5*Data[Study_Order == s, ]$Conjugate[i] /
                           max(Data[Study_Order == s, ]$Conjugate))
        }
      }
      Edges = rbind(Edges, data.frame(Source = from, Target = to))
    }
  }
  Edges = na.omit(distinct(Edges, .keep_all = TRUE))
  Edges_2 = Edges
  Edges_2$ID = seq(1, nrow(Edges), 1)
  for (i in 1:(nrow(Edges)-1)) {
    for (j in (i+1):nrow(Edges)) {
      if (Edges[i, 2]==Edges[j, 1] & Edges[j, 2]==Edges[i, 1]) {
        Edges_2 = Edges_2 %>% filter(ID != j)
      }
    }
  }
  Edges = Edges_2

  Weighted_Graph = graph_from_data_frame(d=Edges, directed=F)
  simple <- simpleNetwork(Edges)

  return(list(graph = simple, upset = upset_plot,
              Weighted_Graph = plot(Weighted_Graph, edge.width = sizes)))

}

diagnostics <- function(bcnma) {

  stan_settings = bcnma$stan_settings
  Draws = bcnma$Draws
  Model = bcnma$Model$Stan_Out
  chains = stan_settings$chains
  iter = stan_settings$iter - stan_settings$warmup
  X_cont_names = bcnma$X_cont_names
  X_cat_names = bcnma$X_cat_names
  
  # Helpful code to make everything reliably run
  if (TRUE %in% is.na(X_cont_names)) {
    Draws[["Beta_cont"]] = NULL
  }
  if (TRUE %in% is.na(X_cat_names)) {
    Draws[["Beta_cat"]] = NULL
  }
  
  # Obtain trace plots, acf plots, and histograms from posterior draws
  all_trace_plots = all_acf_plots = all_histograms = list()
  Rhat_ESS = data.frame(Parameter = c(), Rhat = c(), Bulk_ESS = c(), Tail_ESS = c())
  for (param in Draws) {
    if (is.null(ncol(param))) {next}
    #Create trace plots, acf plots, and distributions
    trace_plots = acf_plots = histograms = list()
    for (p in 1:ncol(param)) {
      Data <- as.data.frame(param[ ,p])
      names(Data) = "Draws"
      plot_trace <- ggplot(Data) +
        geom_point(aes(x = 1:(chains*iter), y = Draws), size = 0.2) +
        geom_line(aes(x = 1:(chains*iter), y = Draws)) +
        labs(x = "Iteration", y = colnames(param)[p]) +
        theme_minimal()
      trace_plots <- rlist::list.append(trace_plots, plot_trace)
      plot_hist <- ggplot(Data) +
        geom_histogram(aes(x = Draws), color = "black",
                       fill = "lightgrey") +
        labs(x = colnames(param)[p]) +
        theme_minimal()
      histograms <- rlist::list.append(histograms, plot_hist)
      acf_plots <- rlist::list.append(acf_plots, as.numeric(param[ ,p]) )
    }
    names(trace_plots) = names(histograms) = names(acf_plots) = colnames(param)
    all_trace_plots <- rlist::list.append(all_trace_plots, trace_plots)
    all_acf_plots <- rlist::list.append(all_acf_plots, acf_plots)
    all_histograms <- rlist::list.append(all_histograms, histograms)

    #Obtain Rhat values and effective sample sizes
    rhats = bulk_ess = tail_ess = c()
    for (p in 1:ncol(param)) {
      Mat <- matrix(c(0), nrow = iter, ncol = chains)
      for (i in 1:chains) {
        Mat[ , i] = param[ (iter*(i - 1)+1):(iter*i), p]
      }
      rhats <- append(rhats, rstan::Rhat(Mat))
      bulk_ess <- append(bulk_ess, rstan::ess_bulk(Mat))
      tail_ess <- append(tail_ess, rstan::ess_tail(Mat))
    }
    Rhat_ESS = rbind(Rhat_ESS,
                     data.frame(Parameter = colnames(param),
                                Rhat = rhats, Bulk_ESS = bulk_ess,
                                Tail_ESS = tail_ess))
  }
  
  # diagnostics specifically for categorical covariate coefficients
  if (TRUE %in% !is.na(X_cat_names)) {
    for (param in Draws[["Beta_cat"]]) {
      #Create trace plots, acf plots, and distributions
      trace_plots = acf_plots = histograms = list()
      for (p in 1:ncol(param)) {
        Data <- as.data.frame(param[ ,p])
        names(Data) = "Draws"
        plot_trace <- ggplot(Data) +
          geom_point(aes(x = 1:(chains*iter), y = Draws), size = 0.2) +
          geom_line(aes(x = 1:(chains*iter), y = Draws)) +
          labs(x = "Iteration", y = colnames(param)[p]) +
          theme_minimal()
        trace_plots <- rlist::list.append(trace_plots, plot_trace)
        plot_hist <- ggplot(Data) +
          geom_histogram(aes(x = Draws), color = "black",
                         fill = "lightgrey") +
          labs(x = colnames(param)[p]) +
          theme_minimal()
        histograms <- rlist::list.append(histograms, plot_hist)
        acf_plots <- rlist::list.append(acf_plots, as.numeric(param[ ,p]) )
      }
      names(trace_plots) = names(histograms) = names(acf_plots) = colnames(param)
      all_trace_plots <- rlist::list.append(all_trace_plots, trace_plots)
      all_acf_plots <- rlist::list.append(all_acf_plots, acf_plots)
      all_histograms <- rlist::list.append(all_histograms, histograms)
      
      #Obtain Rhat values and effective sample sizes
      rhats = bulk_ess = tail_ess = c()
      for (p in 1:ncol(param)) {
        Mat <- matrix(c(0), nrow = iter, ncol = chains)
        for (i in 1:chains) {
          Mat[ , i] = param[ (iter*(i - 1)+1):(iter*i), p]
        }
        rhats <- append(rhats, rstan::Rhat(Mat))
        bulk_ess <- append(bulk_ess, rstan::ess_bulk(Mat))
        tail_ess <- append(tail_ess, rstan::ess_tail(Mat))
      }
      Rhat_ESS = rbind(Rhat_ESS,
                       data.frame(Parameter = colnames(param),
                                  Rhat = rhats, Bulk_ESS = bulk_ess,
                                  Tail_ESS = tail_ess))
    }
  }
  # Count number of divergences
  divergent <- c()
  for (i in 1:chains) {
    divergent <- append(divergent,
                        get_sampler_params(Model, inc_warmup=FALSE)[[i]][,'divergent__'])
  }
  num_div <- sum(divergent)

  # Name parameter types correctly
  if ((TRUE %in% !is.na(X_cont_names)) & (TRUE %in% !is.na(X_cat_names))) {
   names = c("Mu", "SSMu", "Sigma", "Beta_cont", "Beta_cat", "Trt_Effects", "Rel_Trt_Efx", "SSTrt_Effects")
  } else if (TRUE %in% !is.na(X_cont_names)) {
    names = c("Mu", "SSMu", "Sigma", "Beta_cont", "Trt_Effects", "Rel_Trt_Efx", "SSTrt_Effects")
  } else if (TRUE %in% !is.na(X_cat_names)) {
    names = c("Mu", "SSMu", "Sigma", "Beta_cat", "Trt_Effects", "Rel_Trt_Efx", "SSTrt_Effects")
  } else {
    names = c("Mu", "SSMu", "Sigma", "Trt_Effects", "Rel_Trt_Efx", "SSTrt_Effects")
  }
  names(all_trace_plots) = names(all_acf_plots) = names(all_histograms) = names

  return(list(trace_plots = all_trace_plots, acf_plots = all_acf_plots,
              distributions = all_histograms, Rhat_ESS = Rhat_ESS,
              divergences = num_div))
}

Comp_Results_select = function(bcnma, Select_names) {

  # Very similar code to that found in bcnma function, specifically
  # the Component_Results function within it

  Stan_Out = bcnma$Model$Stan_Out
  Study_Order = bcnma$Model$Obj_For_STAN$Study_Order
  comps = bcnma$Model$comps
  Interactions = bcnma$Model$Interactions
  all_trts = bcnma$Model$all_trts
  type = bcnma$Model$type
  Interact_terms = bcnma$Interact_terms

  if (type == "continuous") {
    Label = "Outcome"
  } else if (type %in% c("logodds", "binomial", "binomial cloglog")) {
    Label = "Log Odds"
  } else if (type %in% c("count") ) {
    Label = "Log Lambda"
  } else {
    Label = "Log Mu"
  }

  # Select only component effects that are desired by user
  LogParam_Results = bcnma$component_efxs
  LogParam_Results <- LogParam_Results %>% filter(row.names(LogParam_Results) %in% Select_names)
  LogParam_Results <- LogParam_Results %>% arrange(match(row.names(LogParam_Results), Select_names))
  LogParam_Results$ID <- seq(from=1, to=length(LogParam_Results$Mean), by=1)
  
  if (Interact_terms) {

    col = c("True" = "blue", "Bayes" = "red")
    plot1 <- ggplot(LogParam_Results) +
      geom_point(aes(x = Mean, y = ID), color = "red", size = 2) +
      geom_errorbar(aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                    color = "black", width = 0.3) +
      labs(y = "Component, and Interactions", x = Label) +
      scale_y_continuous(breaks=LogParam_Results$ID, limits = c(0.6, length(LogParam_Results$Mean)+0.4),
                         labels = row.names(LogParam_Results)) +
      geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
      theme_minimal()

    #row.names(LogParam_Results) = row.names(LogParam_Results)
    LogParam_Results <- LogParam_Results %>% select(-ID)

    # Study-specific component effects
    SSMu <- bcnma$Model$Draws$SSMu
    SSMu_plots = list()
    SSMu_tables = list()
    for (c in Select_names) {
      # study-specific components, not including the interaction terms

      #names = colnames(SSMu)[grepl(c, colnames(SSMu))][!grepl("\\*", colnames(SSMu)[grepl(c, colnames(SSMu))])]
      #SSMu_c <- SSMu[names]

      comps_nolabels = colnames(SSMu)
      for (s in unique(Study_Order)) {
        comps_nolabels = gsub(paste0("_", s, "\\."), "", comps_nolabels)
      }
      SSMu_c <- as.data.frame(SSMu[ , (c == comps_nolabels)])
      colnames(SSMu_c) = colnames(SSMu)[c == comps_nolabels]
      c = gsub("\\*", "\\\\*", c)
      names = gsub(paste0(c, "_"), "", colnames(SSMu_c))
      c = gsub("\\\\", "", c)

      CI_bounds <- apply(SSMu_c, 2,
                         function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
      SSMu_c_Results <- try(data.frame(Mean = round(colMeans(SSMu_c), digits = 3),
                                       CI_2.5 = round(CI_bounds[1,], digits = 3),
                                       CI_97.5 = round(CI_bounds[2,], digits = 3)))
      SSMu_c_Results$ID <- seq(from=1, to=length(SSMu_c_Results$Mean), by=1)
      #names = flatten(strsplit(names, split = "_"))
      #names = unlist(names[names != c])
      plot <- ggplot(SSMu_c_Results) +
        geom_point(aes(x = Mean, y = ID), color = "red", size = 2) +
        geom_errorbar(aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                      color = "black", width = 0.3) +
        labs(y = "Study", x = Label, title = paste0("Study-Specific Effect of Component \"", c, "\"")) +
        scale_y_continuous(breaks=SSMu_c_Results$ID, limits = c(0.5, length(SSMu_c_Results$Mean)+0.2),
                           labels = names) + geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
        geom_vline(xintercept = LogParam_Results[row.names(LogParam_Results) == c, ]$Mean, color = "red") +
        theme_minimal()
      SSMu_plots = rlist::list.append(SSMu_plots, plot)
      SSMu_c_Results <- SSMu_c_Results %>% select(-ID)
      row.names(SSMu_c_Results) = names
      SSMu_tables = rlist::list.append(SSMu_tables, SSMu_c_Results)
    }
    names(SSMu_plots) = Select_names

  } else {

    col = c("True" = "blue", "Bayes" = "red")
    plot1 <- ggplot(LogParam_Results) +
      geom_point(aes(x = Mean, y = ID), color = "red", size = 2) +
      geom_errorbar(aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                    color = "black", width = 0.3) +
      labs(y = "Components", x = Label) +
      scale_y_continuous(breaks=LogParam_Results$ID, limits = c(0.6, length(LogParam_Results$Mean)+0.4),
                         labels = row.names(LogParam_Results)) +
      geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
      theme_minimal()

    #row.names(LogParam_Results) = Select_names
    LogParam_Results <- LogParam_Results %>% select(-ID)

    # Study-specific component effects
    SSMu <- bcnma$Model$Draws$SSMu
    SSMu_plots = list()
    SSMu_tables = list()
    for (c in Select_names) {
      # study-specific components, not including the interaction terms
      names = colnames(SSMu)[grepl(c, colnames(SSMu))][!grepl("\\*", colnames(SSMu)[grepl(c, colnames(SSMu))])]
      SSMu_c <- SSMu[names]
      CI_bounds <- apply(SSMu_c, 2,
                         function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
      SSMu_c_Results <- data.frame(Mean = round(colMeans(SSMu_c), digits = 3),
                                   CI_2.5 = round(CI_bounds[1,], digits = 3),
                                   CI_97.5 = round(CI_bounds[2,], digits = 3))
      SSMu_c_Results$ID <- seq(from=1, to=length(SSMu_c_Results$Mean), by=1)
      names = flatten(strsplit(names, split = "_"))
      names = unlist(names[names != c])
      plot <- ggplot(SSMu_c_Results) +
        geom_point(aes(x = Mean, y = ID), color = "red", size = 2) +
        geom_errorbar(aes(x = Mean, y = ID, xmin = CI_2.5, xmax = CI_97.5),
                      color = "black", width = 0.3) +
        labs(y = "Study", x = Label, title = paste0("Study-Specific Effect of Component \"", c, "\"")) +
        scale_y_continuous(breaks=SSMu_c_Results$ID, limits = c(0.5, length(SSMu_c_Results$Mean)+0.2),
                           labels = names) + geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
        geom_vline(xintercept = LogParam_Results[row.names(LogParam_Results) == c, ]$Mean, color = "red") +
        theme_minimal()
      SSMu_plots = rlist::list.append(SSMu_plots, plot)
      SSMu_c_Results <- SSMu_c_Results %>% select(-ID)
      row.names(SSMu_c_Results) = names
      SSMu_tables = rlist::list.append(SSMu_tables, SSMu_c_Results)
    }
    names(SSMu_plots) = Select_names

  }

  return(list(Table = LogParam_Results, plot = plot1, SSCompEfxs_tables = SSMu_tables,
              SSCompEfxs_plots = SSMu_plots))

}

Trt_Results_select = function(bcnma, Select_names) {
  
  # Very similar code to that found in bcnma function, specifically
  # the Treatment_Results function within it

  Stan_Out = bcnma$Model$Stan_Out
  Study_Order = bcnma$Model$Obj_For_STAN$Study_Order
  comps = bcnma$Model$comps
  all_trts = bcnma$Model$all_trts
  prim_trts = bcnma$Model$prim_trts
  type = bcnma$Model$type
  Type_Indicator = bcnma$Model$Type_Indicator
  TrtEfx_Results = bcnma$abs_trt_outcome
  Interactions = bcnma$Design$Interactions
  Settings = bcnma$Settings
  
  Data = Settings$Data
  Study_Trts = Settings$Study_Trts
  Study_Refs = Settings$Study_Refs
  suppress_Int = Settings$suppress_Int
  X_cont_names = Settings$X_cont_names
  Prior_Params = Settings$Prior_Params
  X_cat_names = Settings$X_cat_names
  comp_priors = Settings$comp_priors
  fixed_efx = Settings$fixed_efx
  Interact_terms = Settings$Interact_terms
  sig_prior_dist = Settings$sig_prior_dist
  baseline = Settings$baseline
  Outcome_Names = Settings$Outcome_Names
  base_fixed_efx = Settings$base_fixed_efx
  base_interact = Settings$base_interact
  stan_settings = Settings$stan_settings
  Old_Int = Settings$Old_Int
  New_Int = Settings$New_Int

  Data$type_ind = Type_Indicator
  Data$Study_Trts = Study_Trts
  Data$Study_Refs = Study_Refs



  # Add baseline component to Select_names
  if (!is.na(baseline)) {
      Old_Select_names = Select_names
      Select_names = paste0(baseline, "+", Select_names)
      split_Trts = str_split(Select_names, "\\+")
      for (i in 1:length(split_Trts)) {
        for (j in 1:length(split_Trts[[i]])) {
          if (j==1) {
            trt = split_Trts[[i]][j]
          } else if (j>1 & split_Trts[[i]][j] %in% str_split(trt, "\\+")[[1]]) {
            
          } else {
            trt = paste0(trt, "+", split_Trts[[i]][j])
          }
        }
        Select_names[i] = trt
      }
    } else {
      Old_Select_names = Select_names
    }
  
  # Create C matrix 
  # Need the comps
  Create_C = function(all_trts) {
      T = length(all_trts)
      C = matrix(c(0), ncol = length(comps), nrow = T)
      for (i in 1:T) {
            for (j in 1:length(comps)) {
            if (comps[j] %in% strsplit(all_trts[i], split="\\+")[[1]]) {
              C[i, j] = 1
            } else {
              C[i, j] = 0
            }
          }
        }
        return(list(C=C, c=length(comps)))
  }
  
  C = Create_C(Select_names)$C
  
  # Add interactions to C matrix
  # Need obs_int, Interact_terms, Full_Int
  Full_Int = Old_Int$Full_Int
  obs_int = Old_Int$obs_int
  if (Interact_terms) {
      C_int = C
      C_int = cbind(C_int, matrix(c(0), ncol = obs_int, nrow = nrow(C_int)))
      for (i in 1:nrow(C_int)) {
          X = ifelse(C[i, ] == 0, FALSE, TRUE)
          X = Full_Int[X, X]
          v = as.vector(X)
          if (length(v[v>c]) > 0) {
            C_int[i, sort(v[v>c])] = 1
          }
      }
  } else {
      C_int = C
  }
  
  # Correct the C matrix based on baseline interactions
  # Need Full_Int_new, updated obs_int
  if (Interact_terms & !base_interact) {
  
      Full_Int_new = New_Int$Full_Int_new
      obs_int = New_Int$obs_int
  
      C_int = C
      C_int = cbind(C_int, matrix(c(0), ncol = obs_int, nrow = nrow(C_int)))
      for (i in 1:nrow(C_int)) {
          X = ifelse(C[i, ] == 0, FALSE, TRUE)
          X = Full_Int_new[X, X]
          v = as.vector(X)
          if (length(v[v>c]) > 0) {
              C_int[i, sort(v[v>c])] = 1
          }
      }
      C_int_abs = C_int
      C_int[ , which(baseline == comps)] = rep(0, nrow(C_int))
      
  } else if (Interact_terms & base_interact) {
  
      Full_Int_new = New_Int$Full_Int_new
      obs_int = New_Int$obs_int
  
      C_int = C
      C_int = cbind(C_int, matrix(c(0), ncol = obs_int, nrow = nrow(C_int)))
      for (i in 1:nrow(C_int)) {
          X = ifelse(C[i, ] == 0, FALSE, TRUE)
          X = Full_Int_new[X, X]
          v = as.vector(X)
          if (length(v[v>c]) > 0) {
              C_int[i, sort(v[v>c])] = 1
          }
      }
      C_int_abs = C_int
      C_int[ , which(baseline == comps)] = rep(0, nrow(C_int))
          
  }


  
  if (type == "continuous") {
    Data$Conjugate_2 = 1/Data$Conjugate
    Label = "Outcome"
  } else if (type=="logodds" | type=="binomial") {
    Data$Conjugate_2 = Data$Conjugate
    for (i in length(Type_Indicator)) {
      if (Type_Indicator[i] == 0) {
        Data$Conjugate_2[i] = 1/(Data$Conjugate[i])
      } else {
        Data$Conjugate_2[i] = Data$Conjugate[i]
      }
    }
    Label = "Log Odds"
  } else if (type == "binomial") {
    Label = "Log Odds"
    Data$Conjugate_2 = Data$Conjugate
  } else if (type == "count") {
    Label = "Log Lambda"
    Data$Conjugate_2 = Data$Conjugate
  } else if (type == "negative binomial") {
    Label = "Log Mu"
    Data$Conjugate_2 = Data$Conjugate
  } else if (type == "ordinal probit") {
    Label = "Log Mu"
    Data$Conjugate_2 = rowSums(Data[Outcome_Names])
  } else {
    Label = "Log Mu"
    Data$Conjugate_2 = Data$Conjugate
  }

  Data$Conjugate_2 = Data$Conjugate_2*(15/max(Data$Conjugate_2[Data$Study_Trts %in% Select_names | 
                                              Data$Study_Refs %in% Select_names]))


  ######      Should move this to the end     ########
  # Select only treatment effects that are desired by user
  #TrtEfx_Results <- TrtEfx_Results %>% filter(row.names(TrtEfx_Results) %in% Select_names)
  #TrtEfx_Results <- TrtEfx_Results %>% arrange(match(row.names(TrtEfx_Results), Select_names))
  
  Mu = as.matrix(bcnma$Draws$Mu)
  
  Abs_TrtEfx_Draws = t(C_int_abs%*%t(Mu))
  Rel_TrtEfx_Draws = t(C_int%*%t(Mu))
  colnames(Abs_TrtEfx_Draws) = Old_Select_names
  colnames(Rel_TrtEfx_Draws) = Old_Select_names
  
  TrtEfx_CI_bounds <- apply(Abs_TrtEfx_Draws, 2,
                            function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
  Abs_TrtEfx_Results <- data.frame(Mean = round(colMeans(Abs_TrtEfx_Draws), digits = 3),
                                   CI_2.5 = round(TrtEfx_CI_bounds[1,], digits = 3),
                                   CI_97.5 = round(TrtEfx_CI_bounds[2,], digits = 3))
  Abs_TrtEfx_Results$ID <- seq(from=1, to=length(Abs_TrtEfx_Results$Mean), by=1)
  
  
  TrtEfx_CI_bounds <- apply(Rel_TrtEfx_Draws, 2,
                            function(x) {return(quantile(x, probs = c(0.025, 0.975)))})
  Rel_TrtEfx_Results <- data.frame(Mean = round(colMeans(Rel_TrtEfx_Draws), digits = 3),
                                   CI_2.5 = round(TrtEfx_CI_bounds[1,], digits = 3),
                                   CI_97.5 = round(TrtEfx_CI_bounds[2,], digits = 3))
  Rel_TrtEfx_Results$ID <- seq(from=1, to=length(Rel_TrtEfx_Results$Mean), by=1)
  

  col = c("True" = "blue", "Bayes" = "red")
  plot1 <- ggplot(Abs_TrtEfx_Results) +
    geom_point(aes(y = ID, x = Mean), color = "red", size = 2) + 
    geom_errorbar(aes(y = ID, x = Mean, xmin = CI_2.5, xmax = CI_97.5),
                  color = "black", width = 0.2)  +
    geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
    labs(y = "Treatments", x = Label) +
    scale_y_continuous(breaks=Abs_TrtEfx_Results$ID, labels = Old_Select_names) +
    theme_minimal()
  
  row.names(Abs_TrtEfx_Results) = Old_Select_names
  Abs_TrtEfx_Results <- Abs_TrtEfx_Results %>% select(-ID)
  
  
  col = c("True" = "blue", "Bayes" = "red")
  plot2 <- ggplot(Rel_TrtEfx_Results) +
    geom_point(aes(y = ID, x = Mean), color = "red", size = 2) + 
    geom_errorbar(aes(y = ID, x = Mean, xmin = CI_2.5, xmax = CI_97.5),
                  color = "black", width = 0.2)  +
    geom_vline(xintercept = 0, color = "blue", linetype = "longdash") +
    labs(y = "Treatments", x = Label) +
    scale_y_continuous(breaks=Rel_TrtEfx_Results$ID, labels = Old_Select_names) +
    theme_minimal()
  
  row.names(Rel_TrtEfx_Results) = Old_Select_names
  Rel_TrtEfx_Results <- Rel_TrtEfx_Results %>% select(-ID)

  return(list(Abs_Efx_Table = Abs_TrtEfx_Results, Abs_Efx_plot = plot1,
              Rel_Efx_Table = Rel_TrtEfx_Results, Rel_Efx_plot = plot2))
  
}
