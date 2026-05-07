'===========================================================
'Note:
' use raw_data_pooled_icp.wf1
' set working directory to folder containing raw_data_pooled_icp.wf1'
scalar nboot_run = 1000'(this indicate number of bootstrap iterations; to speed up prg file run during testing, set to small number i.e. 10; for final results, set to 1000)
%default_dir = "C:\Users\xxx\Downloads"
'===============================================================

'===========================================================
'===========================================================
' ROTTERDAM DEMAND SYSTEM ESTIMATION - POOLED ANALYSIS
'===========================================================
'===========================================================

'===========================================================
' SECTION 0: FLOWCHART AND CONFIGURATION
'===========================================================

'----------------------------
' 0.1 Analysis Flowchart
'----------------------------
' +================================================================+
' |  ROTTERDAM DEMAND SYSTEM ESTIMATION - POOLED ANALYSIS         |
' |  Sample Categories: Low Exp (Q1+Q2), High Exp (Q3+Q4), Pooled |
' +================================================================+
'                              |
'                              v
' +------------------------------------------------+
' | 1. DATA PREPARATION (Years 2017, 2021)         |
' |    1.1 Sample selection                        |
' |    1.2 Log price transformations               |
' |    1.3 Log quantity transformations            |
' |    * 11 food categories (10 estimated+alcohol) |
' +------------------------+------------------------+
'                          |
'                          v
' +------------------------------------------------+
' | 2. INDEX CONSTRUCTION                          |
' |    2.1 Total expenditure: M = SUM(p_i x q_i)  |
' |    2.2 Price/quantity indices (logP, logQ)     |
' |    2.3 Real expenditure: logMP = logM - logP   |
' |    2.4 Price and quantity levels               |
' +------------------------+------------------------+
'                          |
'                          v
' +------------------------------------------------+
' | 3. DESCRIPTIVE STATISTICS                      |
' |    3.1 Overall sample statistics               |
' |    3.2 Stats by expenditure category           |
' |    3.3 Stats by per capita food exp (USD PPP)  |
' +------------------------+------------------------+
'                          |
'                          v
' +------------------------------------------------+
' | 4. ENGEL CURVE ESTIMATION                      |
' |    [LOOP: Pooled, Q1, Q2, Q3, Q4]             |
' |    4.1 Engel Curve Loop:                       |
' |        4.1.1 Set sample selection              |
' |        4.1.2 Equation estimation               |
' |        4.1.3 Coefficient extraction & recovery |
' |        4.1.4 Calculate income elasticities     |
' |        4.1.5 Bootstrap SEs for elasticities    |
' |        4.1.6 Create results table              |
' |    4.2 Fitted Shares & Engel Curve Plots       |
' |        4.2.1 Extract alpha/beta (pooled)       |
' |        4.2.2 Compute fitted budget shares      |
' |        4.2.3 Plot: shares vs real expenditure  |
' |        4.2.4 Plot: shares vs GDP per cap PPP   |
' |        4.2.5 Summary table of fitted shares    |
' +------------------------+------------------------+
'                          |
'                          v
' +------------------------------------------------+
' | 5. LEVELS ESTIMATES (POOLED)                   |
' |    5.1 Budget share means (w_i)                |
' |    5.2 Theta coefficients (theta_i = w_i+beta) |
' |    5.3 Composite price index (Pp)              |
' |    5.4 LHS variables - relative quantities     |
' |    5.5 LHS variables - absolute quantities     |
' +------------------------+------------------------+
'                          |
'                          v
' +------------------------------------------------+
' | 6. UNRESTRICTED DEMAND SYSTEMS                 |
' |    [LOOP: Low Exp, High Exp, Pooled]           |
' |    6.1 Absolute quantities (w_i*ln q_i)        |
' |        6.1.1 Set sample, 6.1.2 Estimate       |
' |    6.2 Relative quantities (w_i*(lnq-lnQ))    |
' |        6.2.1 Set sample, 6.2.2 Estimate       |
' +------------------------+------------------------+
'                          |
'                          v
' +------------------------------------------------+
' | 7. RESTRICTED DEMAND SYSTEMS (SUR/FIML)        |
' |    [LOOP: Low Exp, High Exp, Pooled]           |
' |    Spec: w_i(lnq_i-lnQ) = a_i+b_i*logQ+Σπ_ij*lnp_j |
' |                                                |
' |    7.1 Homogeneity: SUM(pi_ij)=0              |
' |        7.1.1 Sample, 7.1.2 Estimate           |
' |        7.1.3 Bootstrap (wild residual)         |
' |    7.2 Symmetry+Homogeneity: pi_ij=pi_ji      |
' |        7.2.1 Sample, 7.2.2 Estimate           |
' |        7.2.3 Mean budget shares                |
' |        7.2.4 Bootstrap (7.2.4.1-8)            |
' |        7.2.5 Elasticities (7.2.5.1-6)         |
' |    7.3 PI: pi_ij=phi*theta_i*theta_j           |
' |        7.3.1 Sample, 7.3.2 Estimate           |
' |    7.5 Bootstrap for PI Model                  |
' |    7.6 No-Price: pi_ij=0                       |
' |    7.7 Bootstrap for No-Price Model            |
' +--------+------------------+--------------------+
'          |                  |                    |
'          v                  v                    v
' +----------------+  +------------------+  +------------------+
' | 7.2.5          |  | 8. ASYMPTOTIC LR |  | 10. POOLING      |
' | ELASTICITY     |  |    TESTS         |  |     TEST         |
' | CALCULATION    |  | UR,H,S,PI,NP     |  | (2017 vs 2021)   |
' | (Symmetry)     |  | Re-estimate,     |  +------------------+
' |                |  | compute LR,      |  | 11. POOLING BOOT |
' | * Income       |  | chi-sq p-values  |  | [LOOP: Low, High,|
' | * Own-price    |  +------------------+  |  All Quartiles]  |
' | * Bootstrap SE |  | 9. BOOTSTRAP LR  |  | 11.1 Homogeneity |
' | * By sample    |  | 9.1  H vs S      |  | 11.2 Symmetry    |
' +----------------+  | 9.2  H vs PI     |  | 11.3 PI          |
'                     | 9.3  S vs PI     |  | 11.4 No-Price    |
'                     | 9.4  H vs NP     |  +------------------+
'                     | 9.5  S vs NP     |
'                     | 9.6  PI vs NP    |
'                     | 9.7  UR vs H     |
'                     | 9.8  UR vs S     |
'                     | 9.9  UR vs PI    |
'                     | 9.10 UR vs NP    |
'                     +------------------+
'                              |
'                              v
' +------------------------------------------------------+
' | 12. LOW vs HIGH EXP POOLING TEST (BOOTSTRAP)         |
' |     Test 1: Homogeneity, Test 2: Symmetry            |
' |     Test 3: PI, Test 4: No-Price                     |
' +------------------------------------------------------+
'                              |
'                              v
' +------------------------------------------------------+
' | 12*. INFORMATION INACCURACIES TABLE                  |
' |  (* duplicate section number in code)                |
' |  12.1 Initialize storage                             |
' |  12.2 Loop over samples (Low, High, Pooled)          |
' |  12.3 Create results table                           |
' |  12.4 Create summary table (compact)                 |
' +------------------------------------------------------+
'                              |
'                              v
' +------------------------------------------------------+
' | 13. HICKSIAN CROSS-PRICE ELASTICITY MATRIX EXPORT    |
' |     13.0 Setup, 13.1 Loop (Low, High, Pooled)        |
' |     13.1.1-7: Sample, Estimate, Shares, Slutsky,     |
' |               CPE matrix, Bootstrap SE, Export CSV    |
' |     13.2 Restore sample                               |
' +------------------------------------------------------+
'                              |
'                              v
' +------------------------------------------------------+
' | 14. MARSHALLIAN CROSS-PRICE ELASTICITY MATRIX EXPORT |
' |     14.0 Setup, 14.1 Loop (Low, High, Pooled)        |
' |     14.1.1-9: Sample, Estimate, Shares, Income elast,|
' |       Slutsky, Hicksian, Marshallian, Boot SE, Export |
' |     14.2 Restore sample                               |
' +------------------------------------------------------+
'
' Legend:
'   SUR  = Seemingly Unrelated Regression
'   FIML = Full Information Maximum Likelihood
'   LR   = Likelihood Ratio
'   UR = Unrestricted Relative, H = Homogeneity,
'   S = Symmetry, PI = Preference Independence, NP = No-Price
'   Sample Categories: low_exp, high_exp, pooled

'----------------------------
' 0.2 Configuration Parameters
'----------------------------
' BOOTSTRAP SETTINGS:
'   !nboot = Number of bootstrap replications (set in Section 6.2, 6.4, 6.6, 6.8)
'   Recommended: 500-1000 for final results, 10 for testing
'
' FOOD CATEGORIES (11 total):
'   Estimated (10): Staples, Meat, Fish, Milk, Oils, Fruits, Vegetables, Other, Sweets, Beverages
'   Omitted (1):    Alcohol (recovered via adding-up constraints)
'
' COEFFICIENT INDEXING SYSTEM:
'   Intercepts:     c(1) to c(10)      - alpha_1 to alpha_10
'   Income:         c(11) to c(20)     - beta_1 to beta_10
'   Own-prices:     c(101), c(111), ..., c(200)  - pi_11, pi_22, ..., pi_10,10
'   Cross-prices:   c(102), c(103), ... - pi_ij where i≠j
'   Pattern: Equation i uses c(10i+1) to c(10i+10) for prices
'
' THEORETICAL RESTRICTIONS:
'   Adding-up:    SUMalpha_i = 0, SUMbeta_i = 0, SUMpi_ij = 0 for each j
'   Homogeneity:  SUMpi_ij = 0 for each i (imposed in models 6.1+)
'   Symmetry:     pi_ij = pi_ji (imposed in models 6.3+)
'   PI:           pi_ij = phi(theta_i)(theta_j) where theta_i = w_i + beta_i (imposed in model 6.5)


'===========================================================
' SECTION 1: DATA PREPARATION AND SETUP
'===========================================================

'----------------------------
' 1.1 Sample Selection
'----------------------------
' Select pooled sample with years 2017 and 2021
' This defines the working sample for all subsequent analysis
smpl @all if year=2017 or year=2021

'----------------------------
' 1.2 Log Price Variables
'----------------------------
' Create natural log of price variables for all 11 food categories
' These are used in the Rotterdam model specification
series ln_staples_p    = @log(staples_p)
series ln_meat_p       = @log(meat_p)
series ln_fish_p       = @log(fish_p)
series ln_milk_p       = @log(milk_p)
series ln_oils_p       = @log(oils_p)
series ln_fruits_p     = @log(fruits_p)
series ln_vegetables_p = @log(vegetables_p)
series ln_other_p      = @log(other_p)
series ln_sweets_p     = @log(sweets_p)
series ln_beverages_p  = @log(beverages_p)
series ln_alcohol_p    = @log(alcohol_p)

'----------------------------
' 1.3 Log Quantity Variables
'----------------------------
' Create natural log of quantity variables for all 11 food categories
series ln_staples_q    = @log(staples_q)
series ln_meat_q       = @log(meat_q)
series ln_fish_q       = @log(fish_q)
series ln_milk_q       = @log(milk_q)
series ln_oils_q       = @log(oils_q)
series ln_fruits_q     = @log(fruits_q)
series ln_vegetables_q = @log(vegetables_q)
series ln_other_q      = @log(other_q)
series ln_sweets_q     = @log(sweets_q)
series ln_beverages_q  = @log(beverages_q)
series ln_alcohol_q    = @log(alcohol_q)


'===========================================================
' SECTION 2: INDEX CONSTRUCTION
'===========================================================

'----------------------------
' 2.1 Total Food Expenditure (M)
'----------------------------
' Compute total food expenditure: M = SUM(p_i  x  q_i)
' This represents total spending across all 11 food categories
series M =  staples_p*staples_q + meat_p*meat_q + fish_p*fish_q + milk_p*milk_q + oils_p*oils_q + fruits_p*fruits_q _
          + vegetables_p*vegetables_q + other_p*other_q + sweets_p*sweets_q + beverages_p*beverages_q + alcohol_p*alcohol_q

'----------------------------
' 2.2 Price and Quantity Indices
'----------------------------
' Divisia price index: logP = SUM(w_i  x  ln p_i)
' Budget share weighted average of log prices
series logP =  staples_w*ln_staples_p + meat_w*ln_meat_p + fish_w*ln_fish_p + milk_w*ln_milk_p + oils_w*ln_oils_p + fruits_w*ln_fruits_p _
            + vegetables_w*ln_vegetables_p + other_w*ln_other_p + sweets_w*ln_sweets_p + beverages_w*ln_beverages_p + alcohol_w*ln_alcohol_p

' Divisia quantity index: logQ = SUM(w_i  x  ln q_i)
' Budget share weighted average of log quantities
series logQ =  staples_w*ln_staples_q + meat_w*ln_meat_q + fish_w*ln_fish_q + milk_w*ln_milk_q + oils_w*ln_oils_q + fruits_w*ln_fruits_q _
            + vegetables_w*ln_vegetables_q + other_w*ln_other_q + sweets_w*ln_sweets_q + beverages_w*ln_beverages_q + alcohol_w*ln_alcohol_q

'----------------------------
' 2.3 Real Expenditure Index
'----------------------------
' Log of total expenditure
series logM  = @log(M)

' Log real expenditure: log(M/P) = logM - logP
' This measures purchasing power adjusted for price changes
series logMP = logM - logP

'----------------------------
' 2.4 Price and Quantity Levels
'----------------------------
' Convert log indices to levels (optional, for interpretation)
series P = @exp(logP)
series Q = @exp(logQ)


'===========================================================
' SECTION 3: DESCRIPTIVE STATISTICS
'===========================================================
' Generate descriptive statistics tables for:
'   - Budget shares (_w suffix)
'   - Per capita food expenditure USD PPP (_PCAPPP suffix)
' Both overall and by expenditure quartiles

'----------------------------
' 3.1 Overall Descriptive Statistics
'----------------------------
' Sample: Pooled 2017 and 2021
smpl @all if year=2017 or year=2021

' List of food items and corresponding variable names
!nfoods = 11
' Delete any existing variables from previous runs
delete(noerr) food_w_series food_pcappp_series food_names
svector(!nfoods) food_w_series
svector(!nfoods) food_pcappp_series

' Budget share variables (_w)
food_w_series(1) = "staples_w"
food_w_series(2) = "meat_w"
food_w_series(3) = "fish_w"
food_w_series(4) = "milk_w"
food_w_series(5) = "oils_w"
food_w_series(6) = "fruits_w"
food_w_series(7) = "vegetables_w"
food_w_series(8) = "other_w"
food_w_series(9) = "sweets_w"
food_w_series(10) = "beverages_w"
food_w_series(11) = "alcohol_w"

' Per capita USD PPP variables (_PCAPPP)
food_pcappp_series(1) = "staples_pcappp"
food_pcappp_series(2) = "meat_pcappp"
food_pcappp_series(3) = "fish_pcappp"
food_pcappp_series(4) = "milk_pcappp"
food_pcappp_series(5) = "oils_pcappp"
food_pcappp_series(6) = "fruits_pcappp"
food_pcappp_series(7) = "vegetables_pcappp"
food_pcappp_series(8) = "other_pcappp"
food_pcappp_series(9) = "sweets_pcappp"
food_pcappp_series(10) = "beverages_pcappp"
food_pcappp_series(11) = "alcohol_pcappp"

' Food item names
svector(!nfoods) food_names
food_names(1) = "Staples"
food_names(2) = "Meat"
food_names(3) = "Fish"
food_names(4) = "Milk"
food_names(5) = "Oils & Fats"
food_names(6) = "Fruits"
food_names(7) = "Vegetables"
food_names(8) = "Other Foods"
food_names(9) = "Sweets"
food_names(10) = "Beverages"
food_names(11) = "Alcohol"

' --- Table 1: Budget Shares ---
table table_desc_w
table_desc_w(1,1) = "Descriptive Statistics: Budget Shares"
table_desc_w(2,1) = "Pooled Sample: 2017 and 2021"
table_desc_w(3,1) = " "
table_desc_w(4,1) = "Food Item"
table_desc_w(4,2) = "Variable"
table_desc_w(4,3) = "Obs"
table_desc_w(4,4) = "Mean"
table_desc_w(4,5) = "Std Dev"
table_desc_w(4,6) = "Min"
table_desc_w(4,7) = "Max"

!row = 5
for !i = 1 to !nfoods
  %w_var = food_w_series(!i)
  table_desc_w(!row, 1) = food_names(!i)
  table_desc_w(!row, 2) = food_w_series(!i)
  table_desc_w(!row, 3) = @str(@obs({%w_var}))
  table_desc_w(!row, 4) = @str(@mean({%w_var}), "f.4")
  table_desc_w(!row, 5) = @str(@stdev({%w_var}), "f.4")
  table_desc_w(!row, 6) = @str(@min({%w_var}), "f.4")
  table_desc_w(!row, 7) = @str(@max({%w_var}), "f.4")
  !row = !row + 1
next
show table_desc_w

' --- Table 2: Per Capita Expenditure (USD PPP) ---
table table_desc_pcappp
table_desc_pcappp(1,1) = "Descriptive Statistics: Per Capita Expenditure (USD PPP)"
table_desc_pcappp(2,1) = "Pooled Sample: 2017 and 2021"
table_desc_pcappp(3,1) = " "
table_desc_pcappp(4,1) = "Food Item"
table_desc_pcappp(4,2) = "Variable"
table_desc_pcappp(4,3) = "Obs"
table_desc_pcappp(4,4) = "Mean"
table_desc_pcappp(4,5) = "Std Dev"
table_desc_pcappp(4,6) = "Min"
table_desc_pcappp(4,7) = "Max"

!row = 5
for !i = 1 to !nfoods
  %pcappp_var = food_pcappp_series(!i)
  table_desc_pcappp(!row, 1) = food_names(!i)
  table_desc_pcappp(!row, 2) = food_pcappp_series(!i)
  table_desc_pcappp(!row, 3) = @str(@obs({%pcappp_var}))
  table_desc_pcappp(!row, 4) = @str(@mean({%pcappp_var}), "f.2")
  table_desc_pcappp(!row, 5) = @str(@stdev({%pcappp_var}), "f.2")
  table_desc_pcappp(!row, 6) = @str(@min({%pcappp_var}), "f.2")
  table_desc_pcappp(!row, 7) = @str(@max({%pcappp_var}), "f.2")
  !row = !row + 1
next
show table_desc_pcappp

'----------------------------
' 3.2 Descriptive Statistics by Expenditure Category
'----------------------------
' Generate separate tables for Low Expenditure, High Expenditure, and Pooled

!n_samples_desc = 3

svector(!n_samples_desc) desc_cat_labels
desc_cat_labels(1) = "Low Expenditure (Q1 & Q2)"
desc_cat_labels(2) = "High Expenditure (Q3 & Q4)"
desc_cat_labels(3) = "Pooled (2017 & 2021)"

svector(!n_samples_desc) desc_cat_table_names
desc_cat_table_names(1) = "table_desc_w_low_exp"
desc_cat_table_names(2) = "table_desc_w_high_exp"
desc_cat_table_names(3) = "table_desc_w_pooled"

' Loop through each category
for !d = 1 to !n_samples_desc
  
  ' Set sample for this category
  if !d = 1 then
    ' Low Expenditure: Q1 and Q2 combined
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !d = 2 then
      ' High Expenditure: Q3 and Q4 combined
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      if !d = 3 then
        ' Pooled: All data
        smpl @all if year=2017 or year=2021
      endif
    endif
  endif
  
  ' Create table for this category
  %table_name = desc_cat_table_names(!d)
  table {%table_name}
  
  {%table_name}(1,1) = "Descriptive Statistics: " + desc_cat_labels(!d)
  {%table_name}(2,1) = "Pooled Sample: 2017 and 2021"
  {%table_name}(3,1) = " "
  
  ' Headers
  {%table_name}(4,1) = "Food Item"
  {%table_name}(4,2) = "Variable"
  {%table_name}(4,3) = "Obs"
  {%table_name}(4,4) = "Mean"
  {%table_name}(4,5) = "Std Dev"
  {%table_name}(4,6) = "Min"
  {%table_name}(4,7) = "Max"
  
  !row = 5
  
  ' Loop through each food item
  for !i = 1 to !nfoods
    ' Get variable names as string scalars for substitution
    %w_var = food_w_series(!i)
    %pcappp_var = food_pcappp_series(!i)
    
    ' Budget share row
    {%table_name}(!row, 1) = food_names(!i)
    {%table_name}(!row, 2) = food_w_series(!i) + " (Budget Share)"
    {%table_name}(!row, 3) = @str(@obs({%w_var}))
    {%table_name}(!row, 4) = @str(@mean({%w_var}), "f.4")
    {%table_name}(!row, 5) = @str(@stdev({%w_var}), "f.4")
    {%table_name}(!row, 6) = @str(@min({%w_var}), "f.4")
    {%table_name}(!row, 7) = @str(@max({%w_var}), "f.4")
    !row = !row + 1
    
    ' Per capita USD PPP row
    {%table_name}(!row, 1) = food_names(!i)
    {%table_name}(!row, 2) = food_pcappp_series(!i) + " (USD PPP)"
    {%table_name}(!row, 3) = @str(@obs({%pcappp_var}))
    {%table_name}(!row, 4) = @str(@mean({%pcappp_var}), "f.2")
    {%table_name}(!row, 5) = @str(@stdev({%pcappp_var}), "f.2")
    {%table_name}(!row, 6) = @str(@min({%pcappp_var}), "f.2")
    {%table_name}(!row, 7) = @str(@max({%pcappp_var}), "f.2")
    !row = !row + 1
  next
  
  show {%table_name}
next

' Restore pooled sample
smpl @all if year=2017 or year=2021

'----------------------------
' 3.3 Descriptive Statistics by Expenditure Category (Per Capita Food Expenditure USD PPP)
'----------------------------
' Generate separate tables for Low Expenditure, High Expenditure, and Pooled
' Uses per capita food expenditure (USD PPP) only (_PCAPPP suffix)

!n_samples_pcappp = 3

svector(!n_samples_pcappp) pcappp_cat_labels
pcappp_cat_labels(1) = "Low Expenditure (Q1 & Q2)"
pcappp_cat_labels(2) = "High Expenditure (Q3 & Q4)"
pcappp_cat_labels(3) = "Pooled (2017 & 2021)"

svector(!n_samples_pcappp) pcappp_cat_table_names
pcappp_cat_table_names(1) = "table_desc_pcappp_low_exp"
pcappp_cat_table_names(2) = "table_desc_pcappp_high_exp"
pcappp_cat_table_names(3) = "table_desc_pcappp_pooled"

' Loop through each category
for !d = 1 to !n_samples_pcappp

  ' Set sample for this category
  if !d = 1 then
    ' Low Expenditure: Q1 and Q2 combined
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !d = 2 then
      ' High Expenditure: Q3 and Q4 combined
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      if !d = 3 then
        ' Pooled: All data
        smpl @all if year=2017 or year=2021
      endif
    endif
  endif

  ' Create table for this category
  %table_name = pcappp_cat_table_names(!d)
  table {%table_name}

  {%table_name}(1,1) = "Descriptive Statistics (Per Capita Food Expenditure USD PPP): " + pcappp_cat_labels(!d)
  {%table_name}(2,1) = "Pooled Sample: 2017 and 2021"
  {%table_name}(3,1) = " "

  ' Headers
  {%table_name}(4,1) = "Food Item"
  {%table_name}(4,2) = "Variable"
  {%table_name}(4,3) = "Obs"
  {%table_name}(4,4) = "Mean"
  {%table_name}(4,5) = "Std Dev"
  {%table_name}(4,6) = "Min"
  {%table_name}(4,7) = "Max"

  !row = 5

  ' Loop through each food item
  for !i = 1 to !nfoods
    %pcappp_var = food_pcappp_series(!i)

    ' Per capita USD PPP row
    {%table_name}(!row, 1) = food_names(!i)
    {%table_name}(!row, 2) = food_pcappp_series(!i) + " (USD PPP)"
    {%table_name}(!row, 3) = @str(@obs({%pcappp_var}))
    {%table_name}(!row, 4) = @str(@mean({%pcappp_var}), "f.2")
    {%table_name}(!row, 5) = @str(@stdev({%pcappp_var}), "f.2")
    {%table_name}(!row, 6) = @str(@min({%pcappp_var}), "f.2")
    {%table_name}(!row, 7) = @str(@max({%pcappp_var}), "f.2")
    !row = !row + 1
  next

  show {%table_name}
next

' Restore pooled sample
smpl @all if year=2017 or year=2021


'===========================================================
' SECTION 4: ENGEL CURVE ESTIMATION
'===========================================================
' Estimate Engel curves for multiple sample selections:
'   1. Pooled sample (2017 and 2021)
'   2. Expenditure Quartile 1 (Lowest income countries)
'   3. Expenditure Quartile 2
'   4. Expenditure Quartile 3
'   5. Expenditure Quartile 4 (Highest income countries)

'===========================================================
' SECTION 4.1 LOOP SETUP: Engel curves extimation, recover alcohol coefficients, calculate income elasticities, bootstrap SEs for income elasticities, compile results
'===========================================================
!nboot = nboot_run

' Number of sample selections to loop through
!n_samples_engel = 3

' Create string vectors for table names and labels
svector(!n_samples_engel) table_name_engel
svector(!n_samples_engel) sample_label_engel

' Define table names for each sample
table_name_engel(1) = "table_engel_low_exp"
table_name_engel(2) = "table_engel_high_exp"
table_name_engel(3) = "table_engel_pooled"

' Define labels for table titles
sample_label_engel(1) = "Low Expenditure (Q1 & Q2)"
sample_label_engel(2) = "High Expenditure (Q3 & Q4)"
sample_label_engel(3) = "Pooled (2017 & 2021)"


'===========================================================
' BEGIN LOOP: Estimate Engel curves for each sample
'===========================================================

for !s = 1 to !n_samples_engel

  '-----------------------------------------------------------
  ' 4.1.1: Set sample selection
  '-----------------------------------------------------------
  
  if !s = 1 then
    ' Low Expenditure: Q1 and Q2 combined
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !s = 2 then
      ' High Expenditure: Q3 and Q4 combined
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      if !s = 3 then
        ' Pooled: All data
        smpl @all if year=2017 or year=2021
      endif
    endif
  endif

  '-----------------------------------------------------------
  ' 4.1.2: Equation Estimation
  '-----------------------------------------------------------
  ' Estimate Engel curves for 10 food categories (alcohol omitted)
  ' Specification: w_i = alpha_i + beta_i*log(M/P) + e_i
  ' where w_i is budget share and log(M/P) is real expenditure
  '
  ' The beta_i coefficients measure income responsiveness:
  '   beta_i > 0: luxury good (budget share increases with income)
  '   beta_i < 0: necessity (budget share decreases with income)
  '   beta_i = 0: neutral good (budget share constant with income)

  equation eng_staples_pool.ls    staples_w    c logMP
  equation eng_meat_pool.ls       meat_w       c logMP
  equation eng_fish_pool.ls       fish_w       c logMP
  equation eng_milk_pool.ls       milk_w       c logMP
  equation eng_oils_pool.ls       oils_w       c logMP
  equation eng_fruits_pool.ls     fruits_w     c logMP
  equation eng_vegetables_pool.ls vegetables_w c logMP
  equation eng_other_pool.ls      other_w      c logMP
  equation eng_sweets_pool.ls     sweets_w     c logMP
  equation eng_beverages_pool.ls  beverages_w  c logMP
  equation eng_alcohol_pool.ls    alcohol_w    c logMP

  '-----------------------------------------------------------
  ' 4.1.3: Coefficient Extraction and Alcohol Recovery
  '-----------------------------------------------------------
  ' Extract intercepts (alpha_i) from the Engel curve regressions
  ' @coefs(1) retrieves the first coefficient (intercept)
  scalar alpha_staples    = eng_staples_pool.@coefs(1)
  scalar alpha_meat       = eng_meat_pool.@coefs(1)
  scalar alpha_fish       = eng_fish_pool.@coefs(1)
  scalar alpha_milk       = eng_milk_pool.@coefs(1)
  scalar alpha_oils       = eng_oils_pool.@coefs(1)
  scalar alpha_fruits     = eng_fruits_pool.@coefs(1)
  scalar alpha_vegetables = eng_vegetables_pool.@coefs(1)
  scalar alpha_other      = eng_other_pool.@coefs(1)
  scalar alpha_sweets     = eng_sweets_pool.@coefs(1)
  scalar alpha_beverages  = eng_beverages_pool.@coefs(1)

  ' Extract income coefficients (beta_i) from the Engel curve regressions
  ' @coefs(2) retrieves the second coefficient (slope on logMP)
  scalar beta_staples    = eng_staples_pool.@coefs(2)
  scalar beta_meat       = eng_meat_pool.@coefs(2)
  scalar beta_fish       = eng_fish_pool.@coefs(2)
  scalar beta_milk       = eng_milk_pool.@coefs(2)
  scalar beta_oils       = eng_oils_pool.@coefs(2)
  scalar beta_fruits     = eng_fruits_pool.@coefs(2)
  scalar beta_vegetables = eng_vegetables_pool.@coefs(2)
  scalar beta_other      = eng_other_pool.@coefs(2)
  scalar beta_sweets     = eng_sweets_pool.@coefs(2)
  scalar beta_beverages  = eng_beverages_pool.@coefs(2)

  ' Recover alcohol coefficients using adding-up constraints (Method 1: Recovered)
  ' Adding-up constraints from demand theory: SUM(alpha_i) = 1, SUM(beta_i) = 0
  ' (Budget shares must sum to 1, so alphas sum to 1; betas sum to 0 for homogeneity)
  scalar alpha_alcohol_recovered = 1 - (alpha_staples + alpha_meat + alpha_fish + alpha_milk + alpha_oils + alpha_fruits + alpha_vegetables + alpha_other + alpha_sweets + alpha_beverages)
  scalar beta_alcohol_recovered = -(beta_staples + beta_meat + beta_fish + beta_milk + beta_oils + beta_fruits + beta_vegetables + beta_other + beta_sweets + beta_beverages)

  ' Calculate standard errors for recovered alcohol using variance summation
  ' Since Engel equations are independent OLS: Var(sum) = sum(variances)
  ' SE(alpha_alcohol_recovered) = sqrt(sum of SE(alpha_i)^2)
  scalar var_alpha_alcohol_recovered = eng_staples_pool.@stderrs(1)^2 + eng_meat_pool.@stderrs(1)^2 + eng_fish_pool.@stderrs(1)^2 + eng_milk_pool.@stderrs(1)^2 + eng_oils_pool.@stderrs(1)^2 + eng_fruits_pool.@stderrs(1)^2 + eng_vegetables_pool.@stderrs(1)^2 + eng_other_pool.@stderrs(1)^2 + eng_sweets_pool.@stderrs(1)^2 + eng_beverages_pool.@stderrs(1)^2
  scalar se_alpha_alcohol_recovered = @sqrt(var_alpha_alcohol_recovered)

  ' SE(beta_alcohol_recovered) = sqrt(sum of SE(beta_i)^2)
  scalar var_beta_alcohol_recovered = eng_staples_pool.@stderrs(2)^2 + eng_meat_pool.@stderrs(2)^2 + eng_fish_pool.@stderrs(2)^2 + eng_milk_pool.@stderrs(2)^2 + eng_oils_pool.@stderrs(2)^2 + eng_fruits_pool.@stderrs(2)^2 + eng_vegetables_pool.@stderrs(2)^2 + eng_other_pool.@stderrs(2)^2 + eng_sweets_pool.@stderrs(2)^2 + eng_beverages_pool.@stderrs(2)^2
  scalar se_beta_alcohol_recovered = @sqrt(var_beta_alcohol_recovered)

  ' Calculate t-statistics for recovered alcohol
  scalar t_alpha_alcohol_recovered = alpha_alcohol_recovered / se_alpha_alcohol_recovered
  scalar t_beta_alcohol_recovered = beta_alcohol_recovered / se_beta_alcohol_recovered

  ' Calculate p-values for recovered alcohol (two-tailed test)
  scalar df_eng = eng_staples_pool.@regobs - 2  ' Degrees of freedom: n - k (k=2 parameters)
  scalar p_alpha_alcohol_recovered = 2*(1 - @ctdist(@abs(t_alpha_alcohol_recovered), df_eng))
  scalar p_beta_alcohol_recovered = 2*(1 - @ctdist(@abs(t_beta_alcohol_recovered), df_eng))

  ' Extract directly estimated alcohol coefficients (Method 2: Direct Estimation)
  scalar alpha_alcohol_direct = eng_alcohol_pool.@coefs(1)
  scalar beta_alcohol_direct = eng_alcohol_pool.@coefs(2)
  
  ' Extract standard errors for directly estimated alcohol
  scalar se_alpha_alcohol_direct = eng_alcohol_pool.@stderrs(1)
  scalar se_beta_alcohol_direct = eng_alcohol_pool.@stderrs(2)
  
  ' Calculate t-statistics for directly estimated alcohol
  scalar t_alpha_alcohol_direct = eng_alcohol_pool.@tstats(1)
  scalar t_beta_alcohol_direct = eng_alcohol_pool.@tstats(2)
  
  ' Calculate p-values for directly estimated alcohol
  scalar p_alpha_alcohol_direct = 2*(1 - @ctdist(@abs(t_alpha_alcohol_direct), df_eng))
  scalar p_beta_alcohol_direct = 2*(1 - @ctdist(@abs(t_beta_alcohol_direct), df_eng))

  '-----------------------------------------------------------
  ' 4.1.4: Calculate Income Elasticities
  '-----------------------------------------------------------
  ' Income elasticity: eta_i = 1 + (beta_i / w_i)
  ' Use sample-specific mean budget shares
  
  scalar w_staples_mean = @mean(staples_w)
  scalar w_meat_mean = @mean(meat_w)
  scalar w_fish_mean = @mean(fish_w)
  scalar w_milk_mean = @mean(milk_w)
  scalar w_oils_mean = @mean(oils_w)
  scalar w_fruits_mean = @mean(fruits_w)
  scalar w_vegetables_mean = @mean(vegetables_w)
  scalar w_other_mean = @mean(other_w)
  scalar w_sweets_mean = @mean(sweets_w)
  scalar w_beverages_mean = @mean(beverages_w)
  scalar w_alcohol_mean = @mean(alcohol_w)
  
  scalar eta_staples = 1 + (beta_staples / w_staples_mean)
  scalar eta_meat = 1 + (beta_meat / w_meat_mean)
  scalar eta_fish = 1 + (beta_fish / w_fish_mean)
  scalar eta_milk = 1 + (beta_milk / w_milk_mean)
  scalar eta_oils = 1 + (beta_oils / w_oils_mean)
  scalar eta_fruits = 1 + (beta_fruits / w_fruits_mean)
  scalar eta_vegetables = 1 + (beta_vegetables / w_vegetables_mean)
  scalar eta_other = 1 + (beta_other / w_other_mean)
  scalar eta_sweets = 1 + (beta_sweets / w_sweets_mean)
  scalar eta_beverages = 1 + (beta_beverages / w_beverages_mean)
  scalar eta_alcohol_recovered = 1 + (beta_alcohol_recovered / w_alcohol_mean)
  scalar eta_alcohol_direct = 1 + (beta_alcohol_direct / w_alcohol_mean)

  '-----------------------------------------------------------
  ' 4.1.5: Bootstrap Standard Errors for Income Elasticities
  '-----------------------------------------------------------
  ' Python-style bootstrap: Calculate SE(eta_i) as standard deviation 
  ' of eta_i across B bootstrap replications using wild residual bootstrap
  '
  ' Method:
  '   1. Calculate residuals and fitted values for all 10 Engel equations
  '   2. For each bootstrap iteration b = 1...B:
  '      - Generate wild multiplier v_t ~ Rademacher(1)
  '      - Create bootstrap LHS: w_i* = fitted + residual*v_t
  '      - Re-estimate all 10 Engel OLS equations
  '      - Recover Alcohol beta via adding-up
  '      - Calculate all 11 income elasticities
  '      - Store in bootstrap matrix
  '   3. SE(eta_i) = standard deviation across B replications
  '   4. t-stat = eta_i / SE(eta_i)
  
  ' 4.1.5.1: Calculate residuals and fitted values
  eng_staples_pool.makeresid resid_staples_eng
  eng_meat_pool.makeresid resid_meat_eng
  eng_fish_pool.makeresid resid_fish_eng
  eng_milk_pool.makeresid resid_milk_eng
  eng_oils_pool.makeresid resid_oils_eng
  eng_fruits_pool.makeresid resid_fruits_eng
  eng_vegetables_pool.makeresid resid_vegetables_eng
  eng_other_pool.makeresid resid_other_eng
  eng_sweets_pool.makeresid resid_sweets_eng
  eng_beverages_pool.makeresid resid_beverages_eng
  eng_alcohol_pool.makeresid resid_alcohol_eng
  
  series fit_staples_eng = staples_w - resid_staples_eng
  series fit_meat_eng = meat_w - resid_meat_eng
  series fit_fish_eng = fish_w - resid_fish_eng
  series fit_milk_eng = milk_w - resid_milk_eng
  series fit_oils_eng = oils_w - resid_oils_eng
  series fit_fruits_eng = fruits_w - resid_fruits_eng
  series fit_vegetables_eng = vegetables_w - resid_vegetables_eng
  series fit_other_eng = other_w - resid_other_eng
  series fit_sweets_eng = sweets_w - resid_sweets_eng
  series fit_beverages_eng = beverages_w - resid_beverages_eng
  series fit_alcohol_eng = alcohol_w - resid_alcohol_eng
  
  ' 4.1.5.2: Initialize bootstrap storage matrices
  ' One for recovered alcohol (constraint-based), one for direct estimation
  matrix(!nboot, 11) boot_eta_eng_recovered
  matrix(!nboot, 11) boot_eta_eng_direct
  
  ' Storage for alpha and beta coefficients (all 11 commodities)
  matrix(!nboot, 11) boot_alpha_eng
  matrix(!nboot, 11) boot_beta_eng
  
  ' 4.1.5.3: Wild residual bootstrap loop
  for !b = 1 to !nboot
  
    ' Generate wild multiplier: Rademacher distribution (±1 with equal probability)
    series wild_eng = 2*(rnd>0.5) - 1
    
    ' Create bootstrap dependent variables
    series staples_w_boot = fit_staples_eng + resid_staples_eng*wild_eng
    series meat_w_boot = fit_meat_eng + resid_meat_eng*wild_eng
    series fish_w_boot = fit_fish_eng + resid_fish_eng*wild_eng
    series milk_w_boot = fit_milk_eng + resid_milk_eng*wild_eng
    series oils_w_boot = fit_oils_eng + resid_oils_eng*wild_eng
    series fruits_w_boot = fit_fruits_eng + resid_fruits_eng*wild_eng
    series vegetables_w_boot = fit_vegetables_eng + resid_vegetables_eng*wild_eng
    series other_w_boot = fit_other_eng + resid_other_eng*wild_eng
    series sweets_w_boot = fit_sweets_eng + resid_sweets_eng*wild_eng
    series beverages_w_boot = fit_beverages_eng + resid_beverages_eng*wild_eng
    series alcohol_w_boot = fit_alcohol_eng + resid_alcohol_eng*wild_eng
    
    ' Re-estimate all 11 Engel equations on bootstrap sample
    equation eng_staples_boot.ls staples_w_boot c logMP
    equation eng_meat_boot.ls meat_w_boot c logMP
    equation eng_fish_boot.ls fish_w_boot c logMP
    equation eng_milk_boot.ls milk_w_boot c logMP
    equation eng_oils_boot.ls oils_w_boot c logMP
    equation eng_fruits_boot.ls fruits_w_boot c logMP
    equation eng_vegetables_boot.ls vegetables_w_boot c logMP
    equation eng_other_boot.ls other_w_boot c logMP
    equation eng_sweets_boot.ls sweets_w_boot c logMP
    equation eng_beverages_boot.ls beverages_w_boot c logMP
    equation eng_alcohol_boot.ls alcohol_w_boot c logMP
    
    ' Extract bootstrap alpha coefficients
    scalar alpha_staples_boot = eng_staples_boot.@coefs(1)
    scalar alpha_meat_boot = eng_meat_boot.@coefs(1)
    scalar alpha_fish_boot = eng_fish_boot.@coefs(1)
    scalar alpha_milk_boot = eng_milk_boot.@coefs(1)
    scalar alpha_oils_boot = eng_oils_boot.@coefs(1)
    scalar alpha_fruits_boot = eng_fruits_boot.@coefs(1)
    scalar alpha_vegetables_boot = eng_vegetables_boot.@coefs(1)
    scalar alpha_other_boot = eng_other_boot.@coefs(1)
    scalar alpha_sweets_boot = eng_sweets_boot.@coefs(1)
    scalar alpha_beverages_boot = eng_beverages_boot.@coefs(1)
    scalar alpha_alcohol_boot_direct = eng_alcohol_boot.@coefs(1)
    
    ' Recover Alcohol alpha via adding-up constraint
    scalar alpha_alcohol_boot_recovered = 1 - (alpha_staples_boot + alpha_meat_boot + alpha_fish_boot + alpha_milk_boot + alpha_oils_boot + alpha_fruits_boot + alpha_vegetables_boot + alpha_other_boot + alpha_sweets_boot + alpha_beverages_boot)
    
    ' Extract bootstrap beta coefficients
    scalar beta_staples_boot = eng_staples_boot.@coefs(2)
    scalar beta_meat_boot = eng_meat_boot.@coefs(2)
    scalar beta_fish_boot = eng_fish_boot.@coefs(2)
    scalar beta_milk_boot = eng_milk_boot.@coefs(2)
    scalar beta_oils_boot = eng_oils_boot.@coefs(2)
    scalar beta_fruits_boot = eng_fruits_boot.@coefs(2)
    scalar beta_vegetables_boot = eng_vegetables_boot.@coefs(2)
    scalar beta_other_boot = eng_other_boot.@coefs(2)
    scalar beta_sweets_boot = eng_sweets_boot.@coefs(2)
    scalar beta_beverages_boot = eng_beverages_boot.@coefs(2)
    scalar beta_alcohol_boot_direct = eng_alcohol_boot.@coefs(2)
    
    ' Recover Alcohol beta via adding-up constraint (for recovered method)
    scalar beta_alcohol_boot_recovered = -(beta_staples_boot + beta_meat_boot + beta_fish_boot + beta_milk_boot + beta_oils_boot + beta_fruits_boot + beta_vegetables_boot + beta_other_boot + beta_sweets_boot + beta_beverages_boot)
    
    ' Store bootstrap alpha coefficients
    boot_alpha_eng(!b, 1) = alpha_staples_boot
    boot_alpha_eng(!b, 2) = alpha_meat_boot
    boot_alpha_eng(!b, 3) = alpha_fish_boot
    boot_alpha_eng(!b, 4) = alpha_milk_boot
    boot_alpha_eng(!b, 5) = alpha_oils_boot
    boot_alpha_eng(!b, 6) = alpha_fruits_boot
    boot_alpha_eng(!b, 7) = alpha_vegetables_boot
    boot_alpha_eng(!b, 8) = alpha_other_boot
    boot_alpha_eng(!b, 9) = alpha_sweets_boot
    boot_alpha_eng(!b, 10) = alpha_beverages_boot
    boot_alpha_eng(!b, 11) = alpha_alcohol_boot_recovered
    
    ' Store bootstrap beta coefficients
    boot_beta_eng(!b, 1) = beta_staples_boot
    boot_beta_eng(!b, 2) = beta_meat_boot
    boot_beta_eng(!b, 3) = beta_fish_boot
    boot_beta_eng(!b, 4) = beta_milk_boot
    boot_beta_eng(!b, 5) = beta_oils_boot
    boot_beta_eng(!b, 6) = beta_fruits_boot
    boot_beta_eng(!b, 7) = beta_vegetables_boot
    boot_beta_eng(!b, 8) = beta_other_boot
    boot_beta_eng(!b, 9) = beta_sweets_boot
    boot_beta_eng(!b, 10) = beta_beverages_boot
    boot_beta_eng(!b, 11) = beta_alcohol_boot_recovered
    
    ' Calculate bootstrap income elasticities - Recovered method (using original sample mean budget shares)
    boot_eta_eng_recovered(!b, 1) = 1 + (beta_staples_boot / w_staples_mean)
    boot_eta_eng_recovered(!b, 2) = 1 + (beta_meat_boot / w_meat_mean)
    boot_eta_eng_recovered(!b, 3) = 1 + (beta_fish_boot / w_fish_mean)
    boot_eta_eng_recovered(!b, 4) = 1 + (beta_milk_boot / w_milk_mean)
    boot_eta_eng_recovered(!b, 5) = 1 + (beta_oils_boot / w_oils_mean)
    boot_eta_eng_recovered(!b, 6) = 1 + (beta_fruits_boot / w_fruits_mean)
    boot_eta_eng_recovered(!b, 7) = 1 + (beta_vegetables_boot / w_vegetables_mean)
    boot_eta_eng_recovered(!b, 8) = 1 + (beta_other_boot / w_other_mean)
    boot_eta_eng_recovered(!b, 9) = 1 + (beta_sweets_boot / w_sweets_mean)
    boot_eta_eng_recovered(!b, 10) = 1 + (beta_beverages_boot / w_beverages_mean)
    boot_eta_eng_recovered(!b, 11) = 1 + (beta_alcohol_boot_recovered / w_alcohol_mean)
    
    ' Calculate bootstrap income elasticities - Direct estimation method
    boot_eta_eng_direct(!b, 1) = 1 + (beta_staples_boot / w_staples_mean)
    boot_eta_eng_direct(!b, 2) = 1 + (beta_meat_boot / w_meat_mean)
    boot_eta_eng_direct(!b, 3) = 1 + (beta_fish_boot / w_fish_mean)
    boot_eta_eng_direct(!b, 4) = 1 + (beta_milk_boot / w_milk_mean)
    boot_eta_eng_direct(!b, 5) = 1 + (beta_oils_boot / w_oils_mean)
    boot_eta_eng_direct(!b, 6) = 1 + (beta_fruits_boot / w_fruits_mean)
    boot_eta_eng_direct(!b, 7) = 1 + (beta_vegetables_boot / w_vegetables_mean)
    boot_eta_eng_direct(!b, 8) = 1 + (beta_other_boot / w_other_mean)
    boot_eta_eng_direct(!b, 9) = 1 + (beta_sweets_boot / w_sweets_mean)
    boot_eta_eng_direct(!b, 10) = 1 + (beta_beverages_boot / w_beverages_mean)
    boot_eta_eng_direct(!b, 11) = 1 + (beta_alcohol_boot_direct / w_alcohol_mean)
    
  next
  
  ' 4.1.5.4: Calculate bootstrap standard errors (column-wise standard deviation)
  vector(11) se_eta_boot_recovered = @cstdev(boot_eta_eng_recovered)
  vector(11) se_eta_boot_direct = @cstdev(boot_eta_eng_direct)
  vector(11) se_alpha_boot = @cstdev(boot_alpha_eng)
  vector(11) se_beta_boot = @cstdev(boot_beta_eng)
  
  ' Store individual SEs for easy access in table creation
  scalar se_eta_staples = se_eta_boot_recovered(1)
  scalar se_eta_meat = se_eta_boot_recovered(2)
  scalar se_eta_fish = se_eta_boot_recovered(3)
  scalar se_eta_milk = se_eta_boot_recovered(4)
  scalar se_eta_oils = se_eta_boot_recovered(5)
  scalar se_eta_fruits = se_eta_boot_recovered(6)
  scalar se_eta_vegetables = se_eta_boot_recovered(7)
  scalar se_eta_other = se_eta_boot_recovered(8)
  scalar se_eta_sweets = se_eta_boot_recovered(9)
  scalar se_eta_beverages = se_eta_boot_recovered(10)
  scalar se_eta_alcohol_recovered = se_eta_boot_recovered(11)
  scalar se_eta_alcohol_direct = se_eta_boot_direct(11)
  
  ' Store individual bootstrap SEs for alpha and beta
  scalar se_alpha_staples_boot = se_alpha_boot(1)
  scalar se_alpha_meat_boot = se_alpha_boot(2)
  scalar se_alpha_fish_boot = se_alpha_boot(3)
  scalar se_alpha_milk_boot = se_alpha_boot(4)
  scalar se_alpha_oils_boot = se_alpha_boot(5)
  scalar se_alpha_fruits_boot = se_alpha_boot(6)
  scalar se_alpha_vegetables_boot = se_alpha_boot(7)
  scalar se_alpha_other_boot = se_alpha_boot(8)
  scalar se_alpha_sweets_boot = se_alpha_boot(9)
  scalar se_alpha_beverages_boot = se_alpha_boot(10)
  scalar se_alpha_alcohol_boot = se_alpha_boot(11)
  
  scalar se_beta_staples_boot = se_beta_boot(1)
  scalar se_beta_meat_boot = se_beta_boot(2)
  scalar se_beta_fish_boot = se_beta_boot(3)
  scalar se_beta_milk_boot = se_beta_boot(4)
  scalar se_beta_oils_boot = se_beta_boot(5)
  scalar se_beta_fruits_boot = se_beta_boot(6)
  scalar se_beta_vegetables_boot = se_beta_boot(7)
  scalar se_beta_other_boot = se_beta_boot(8)
  scalar se_beta_sweets_boot = se_beta_boot(9)
  scalar se_beta_beverages_boot = se_beta_boot(10)
  scalar se_beta_alcohol_boot = se_beta_boot(11)
  
  ' 4.1.5.5: Calculate t-statistics and p-values for income elasticities
  scalar t_eta_staples = eta_staples / se_eta_staples
  scalar t_eta_meat = eta_meat / se_eta_meat
  scalar t_eta_fish = eta_fish / se_eta_fish
  scalar t_eta_milk = eta_milk / se_eta_milk
  scalar t_eta_oils = eta_oils / se_eta_oils
  scalar t_eta_fruits = eta_fruits / se_eta_fruits
  scalar t_eta_vegetables = eta_vegetables / se_eta_vegetables
  scalar t_eta_other = eta_other / se_eta_other
  scalar t_eta_sweets = eta_sweets / se_eta_sweets
  scalar t_eta_beverages = eta_beverages / se_eta_beverages
  scalar t_eta_alcohol_recovered = eta_alcohol_recovered / se_eta_alcohol_recovered
  scalar t_eta_alcohol_direct = eta_alcohol_direct / se_eta_alcohol_direct
  
  scalar p_eta_staples = 2*(1 - @ctdist(@abs(t_eta_staples), df_eng))
  scalar p_eta_meat = 2*(1 - @ctdist(@abs(t_eta_meat), df_eng))
  scalar p_eta_fish = 2*(1 - @ctdist(@abs(t_eta_fish), df_eng))
  scalar p_eta_milk = 2*(1 - @ctdist(@abs(t_eta_milk), df_eng))
  scalar p_eta_oils = 2*(1 - @ctdist(@abs(t_eta_oils), df_eng))
  scalar p_eta_fruits = 2*(1 - @ctdist(@abs(t_eta_fruits), df_eng))
  scalar p_eta_vegetables = 2*(1 - @ctdist(@abs(t_eta_vegetables), df_eng))
  scalar p_eta_other = 2*(1 - @ctdist(@abs(t_eta_other), df_eng))
  scalar p_eta_sweets = 2*(1 - @ctdist(@abs(t_eta_sweets), df_eng))
  scalar p_eta_beverages = 2*(1 - @ctdist(@abs(t_eta_beverages), df_eng))
  scalar p_eta_alcohol_recovered = 2*(1 - @ctdist(@abs(t_eta_alcohol_recovered), df_eng))
  scalar p_eta_alcohol_direct = 2*(1 - @ctdist(@abs(t_eta_alcohol_direct), df_eng))

  '-----------------------------------------------------------
  ' 4.1.6: Create Results Summary Table
  '-----------------------------------------------------------
  ' Create comprehensive table with all Engel curve estimation results
  ' Includes all 11 commodities (10 estimated + alcohol recovered)
  
  ' Get table name for this sample
  %tbl_name = table_name_engel(!s)
  table {%tbl_name}

  ' Title and headers
  {%tbl_name}(1,1) = "Engel Curve Estimation Results: " + sample_label_engel(!s)
  {%tbl_name}(2,1) = "Specification: w_i = alpha_i + beta_i*log(M/P) + e_i"
  {%tbl_name}(3,1) = "Sample size: N = " + @str(eng_staples_pool.@regobs, "f.0") + " observations"

  ' Column headers
  {%tbl_name}(4,1) = "Commodity"
  {%tbl_name}(4,2) = "Alpha"
  {%tbl_name}(4,3) = "SE(Alpha)"
  {%tbl_name}(4,4) = "Boot SE(α)"
  {%tbl_name}(4,5) = "t-stat(Alpha)"
  {%tbl_name}(4,6) = "Prob(Alpha)"
  {%tbl_name}(4,7) = "Beta"
  {%tbl_name}(4,8) = "SE(Beta)"
  {%tbl_name}(4,9) = "Boot SE(β)"
  {%tbl_name}(4,10) = "t-stat(Beta)"
  {%tbl_name}(4,11) = "Prob(Beta)"
  {%tbl_name}(4,12) = "R²"
  {%tbl_name}(4,13) = "Income Elast."
  {%tbl_name}(4,14) = "Boot SE(η)"
  {%tbl_name}(4,15) = "t-stat(η)"
  {%tbl_name}(4,16) = "Prob(η)"

  ' Row 5: Staples
  {%tbl_name}(5,1) = "Staples"
  {%tbl_name}(5,2) = @str(eng_staples_pool.@coefs(1), "f.4")
  {%tbl_name}(5,3) = @str(eng_staples_pool.@stderrs(1), "f.4")
  {%tbl_name}(5,4) = @str(se_alpha_staples_boot, "f.4")
  {%tbl_name}(5,5) = @str(eng_staples_pool.@tstats(1), "f.2")
  {%tbl_name}(5,6) = @str(2*(1-@ctdist(@abs(eng_staples_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(5,7) = @str(eng_staples_pool.@coefs(2), "f.4")
  {%tbl_name}(5,8) = @str(eng_staples_pool.@stderrs(2), "f.4")
  {%tbl_name}(5,9) = @str(se_beta_staples_boot, "f.4")
  {%tbl_name}(5,10) = @str(eng_staples_pool.@tstats(2), "f.2")
  {%tbl_name}(5,11) = @str(2*(1-@ctdist(@abs(eng_staples_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(5,12) = @str(eng_staples_pool.@r2, "f.4")
  {%tbl_name}(5,13) = @str(eta_staples, "f.3")
  {%tbl_name}(5,14) = @str(se_eta_staples, "f.4")
  {%tbl_name}(5,15) = @str(t_eta_staples, "f.2")
  {%tbl_name}(5,16) = @str(p_eta_staples, "f.4")

  ' Row 6: Meat
  {%tbl_name}(6,1) = "Meat"
  {%tbl_name}(6,2) = @str(eng_meat_pool.@coefs(1), "f.4")
  {%tbl_name}(6,3) = @str(eng_meat_pool.@stderrs(1), "f.4")
  {%tbl_name}(6,4) = @str(se_alpha_meat_boot, "f.4")
  {%tbl_name}(6,5) = @str(eng_meat_pool.@tstats(1), "f.2")
  {%tbl_name}(6,6) = @str(2*(1-@ctdist(@abs(eng_meat_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(6,7) = @str(eng_meat_pool.@coefs(2), "f.4")
  {%tbl_name}(6,8) = @str(eng_meat_pool.@stderrs(2), "f.4")
  {%tbl_name}(6,9) = @str(se_beta_meat_boot, "f.4")
  {%tbl_name}(6,10) = @str(eng_meat_pool.@tstats(2), "f.2")
  {%tbl_name}(6,11) = @str(2*(1-@ctdist(@abs(eng_meat_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(6,12) = @str(eng_meat_pool.@r2, "f.4")
  {%tbl_name}(6,13) = @str(eta_meat, "f.3")
  {%tbl_name}(6,14) = @str(se_eta_meat, "f.4")
  {%tbl_name}(6,15) = @str(t_eta_meat, "f.2")
  {%tbl_name}(6,16) = @str(p_eta_meat, "f.4")

  ' Row 7: Fish
  {%tbl_name}(7,1) = "Fish"
  {%tbl_name}(7,2) = @str(eng_fish_pool.@coefs(1), "f.4")
  {%tbl_name}(7,3) = @str(eng_fish_pool.@stderrs(1), "f.4")
  {%tbl_name}(7,4) = @str(se_alpha_fish_boot, "f.4")
  {%tbl_name}(7,5) = @str(eng_fish_pool.@tstats(1), "f.2")
  {%tbl_name}(7,6) = @str(2*(1-@ctdist(@abs(eng_fish_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(7,7) = @str(eng_fish_pool.@coefs(2), "f.4")
  {%tbl_name}(7,8) = @str(eng_fish_pool.@stderrs(2), "f.4")
  {%tbl_name}(7,9) = @str(se_beta_fish_boot, "f.4")
  {%tbl_name}(7,10) = @str(eng_fish_pool.@tstats(2), "f.2")
  {%tbl_name}(7,11) = @str(2*(1-@ctdist(@abs(eng_fish_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(7,12) = @str(eng_fish_pool.@r2, "f.4")
  {%tbl_name}(7,13) = @str(eta_fish, "f.3")
  {%tbl_name}(7,14) = @str(se_eta_fish, "f.4")
  {%tbl_name}(7,15) = @str(t_eta_fish, "f.2")
  {%tbl_name}(7,16) = @str(p_eta_fish, "f.4")

  ' Row 8: Milk
  {%tbl_name}(8,1) = "Milk"
  {%tbl_name}(8,2) = @str(eng_milk_pool.@coefs(1), "f.4")
  {%tbl_name}(8,3) = @str(eng_milk_pool.@stderrs(1), "f.4")
  {%tbl_name}(8,4) = @str(se_alpha_milk_boot, "f.4")
  {%tbl_name}(8,5) = @str(eng_milk_pool.@tstats(1), "f.2")
  {%tbl_name}(8,6) = @str(2*(1-@ctdist(@abs(eng_milk_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(8,7) = @str(eng_milk_pool.@coefs(2), "f.4")
  {%tbl_name}(8,8) = @str(eng_milk_pool.@stderrs(2), "f.4")
  {%tbl_name}(8,9) = @str(se_beta_milk_boot, "f.4")
  {%tbl_name}(8,10) = @str(eng_milk_pool.@tstats(2), "f.2")
  {%tbl_name}(8,11) = @str(2*(1-@ctdist(@abs(eng_milk_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(8,12) = @str(eng_milk_pool.@r2, "f.4")
  {%tbl_name}(8,13) = @str(eta_milk, "f.3")
  {%tbl_name}(8,14) = @str(se_eta_milk, "f.4")
  {%tbl_name}(8,15) = @str(t_eta_milk, "f.2")
  {%tbl_name}(8,16) = @str(p_eta_milk, "f.4")

  ' Row 9: Oils & Fats
  {%tbl_name}(9,1) = "Oils & Fats"
  {%tbl_name}(9,2) = @str(eng_oils_pool.@coefs(1), "f.4")
  {%tbl_name}(9,3) = @str(eng_oils_pool.@stderrs(1), "f.4")
  {%tbl_name}(9,4) = @str(se_alpha_oils_boot, "f.4")
  {%tbl_name}(9,5) = @str(eng_oils_pool.@tstats(1), "f.2")
  {%tbl_name}(9,6) = @str(2*(1-@ctdist(@abs(eng_oils_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(9,7) = @str(eng_oils_pool.@coefs(2), "f.4")
  {%tbl_name}(9,8) = @str(eng_oils_pool.@stderrs(2), "f.4")
  {%tbl_name}(9,9) = @str(se_beta_oils_boot, "f.4")
  {%tbl_name}(9,10) = @str(eng_oils_pool.@tstats(2), "f.2")
  {%tbl_name}(9,11) = @str(2*(1-@ctdist(@abs(eng_oils_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(9,12) = @str(eng_oils_pool.@r2, "f.4")
  {%tbl_name}(9,13) = @str(eta_oils, "f.3")
  {%tbl_name}(9,14) = @str(se_eta_oils, "f.4")
  {%tbl_name}(9,15) = @str(t_eta_oils, "f.2")
  {%tbl_name}(9,16) = @str(p_eta_oils, "f.4")

  ' Row 10: Fruits
  {%tbl_name}(10,1) = "Fruits"
  {%tbl_name}(10,2) = @str(eng_fruits_pool.@coefs(1), "f.4")
  {%tbl_name}(10,3) = @str(eng_fruits_pool.@stderrs(1), "f.4")
  {%tbl_name}(10,4) = @str(se_alpha_fruits_boot, "f.4")
  {%tbl_name}(10,5) = @str(eng_fruits_pool.@tstats(1), "f.2")
  {%tbl_name}(10,6) = @str(2*(1-@ctdist(@abs(eng_fruits_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(10,7) = @str(eng_fruits_pool.@coefs(2), "f.4")
  {%tbl_name}(10,8) = @str(eng_fruits_pool.@stderrs(2), "f.4")
  {%tbl_name}(10,9) = @str(se_beta_fruits_boot, "f.4")
  {%tbl_name}(10,10) = @str(eng_fruits_pool.@tstats(2), "f.2")
  {%tbl_name}(10,11) = @str(2*(1-@ctdist(@abs(eng_fruits_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(10,12) = @str(eng_fruits_pool.@r2, "f.4")
  {%tbl_name}(10,13) = @str(eta_fruits, "f.3")
  {%tbl_name}(10,14) = @str(se_eta_fruits, "f.4")
  {%tbl_name}(10,15) = @str(t_eta_fruits, "f.2")
  {%tbl_name}(10,16) = @str(p_eta_fruits, "f.4")

  ' Row 11: Vegetables
  {%tbl_name}(11,1) = "Vegetables"
  {%tbl_name}(11,2) = @str(eng_vegetables_pool.@coefs(1), "f.4")
  {%tbl_name}(11,3) = @str(eng_vegetables_pool.@stderrs(1), "f.4")
  {%tbl_name}(11,4) = @str(se_alpha_vegetables_boot, "f.4")
  {%tbl_name}(11,5) = @str(eng_vegetables_pool.@tstats(1), "f.2")
  {%tbl_name}(11,6) = @str(2*(1-@ctdist(@abs(eng_vegetables_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(11,7) = @str(eng_vegetables_pool.@coefs(2), "f.4")
  {%tbl_name}(11,8) = @str(eng_vegetables_pool.@stderrs(2), "f.4")
  {%tbl_name}(11,9) = @str(se_beta_vegetables_boot, "f.4")
  {%tbl_name}(11,10) = @str(eng_vegetables_pool.@tstats(2), "f.2")
  {%tbl_name}(11,11) = @str(2*(1-@ctdist(@abs(eng_vegetables_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(11,12) = @str(eng_vegetables_pool.@r2, "f.4")
  {%tbl_name}(11,13) = @str(eta_vegetables, "f.3")
  {%tbl_name}(11,14) = @str(se_eta_vegetables, "f.4")
  {%tbl_name}(11,15) = @str(t_eta_vegetables, "f.2")
  {%tbl_name}(11,16) = @str(p_eta_vegetables, "f.4")

  ' Row 12: Other Food
  {%tbl_name}(12,1) = "Other Food"
  {%tbl_name}(12,2) = @str(eng_other_pool.@coefs(1), "f.4")
  {%tbl_name}(12,3) = @str(eng_other_pool.@stderrs(1), "f.4")
  {%tbl_name}(12,4) = @str(se_alpha_other_boot, "f.4")
  {%tbl_name}(12,5) = @str(eng_other_pool.@tstats(1), "f.2")
  {%tbl_name}(12,6) = @str(2*(1-@ctdist(@abs(eng_other_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(12,7) = @str(eng_other_pool.@coefs(2), "f.4")
  {%tbl_name}(12,8) = @str(eng_other_pool.@stderrs(2), "f.4")
  {%tbl_name}(12,9) = @str(se_beta_other_boot, "f.4")
  {%tbl_name}(12,10) = @str(eng_other_pool.@tstats(2), "f.2")
  {%tbl_name}(12,11) = @str(2*(1-@ctdist(@abs(eng_other_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(12,12) = @str(eng_other_pool.@r2, "f.4")
  {%tbl_name}(12,13) = @str(eta_other, "f.3")
  {%tbl_name}(12,14) = @str(se_eta_other, "f.4")
  {%tbl_name}(12,15) = @str(t_eta_other, "f.2")
  {%tbl_name}(12,16) = @str(p_eta_other, "f.4")

  ' Row 13: Sweets
  {%tbl_name}(13,1) = "Sweets"
  {%tbl_name}(13,2) = @str(eng_sweets_pool.@coefs(1), "f.4")
  {%tbl_name}(13,3) = @str(eng_sweets_pool.@stderrs(1), "f.4")
  {%tbl_name}(13,4) = @str(se_alpha_sweets_boot, "f.4")
  {%tbl_name}(13,5) = @str(eng_sweets_pool.@tstats(1), "f.2")
  {%tbl_name}(13,6) = @str(2*(1-@ctdist(@abs(eng_sweets_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(13,7) = @str(eng_sweets_pool.@coefs(2), "f.4")
  {%tbl_name}(13,8) = @str(eng_sweets_pool.@stderrs(2), "f.4")
  {%tbl_name}(13,9) = @str(se_beta_sweets_boot, "f.4")
  {%tbl_name}(13,10) = @str(eng_sweets_pool.@tstats(2), "f.2")
  {%tbl_name}(13,11) = @str(2*(1-@ctdist(@abs(eng_sweets_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(13,12) = @str(eng_sweets_pool.@r2, "f.4")
  {%tbl_name}(13,13) = @str(eta_sweets, "f.3")
  {%tbl_name}(13,14) = @str(se_eta_sweets, "f.4")
  {%tbl_name}(13,15) = @str(t_eta_sweets, "f.2")
  {%tbl_name}(13,16) = @str(p_eta_sweets, "f.4")

  ' Row 14: Beverages
  {%tbl_name}(14,1) = "Beverages"
  {%tbl_name}(14,2) = @str(eng_beverages_pool.@coefs(1), "f.4")
  {%tbl_name}(14,3) = @str(eng_beverages_pool.@stderrs(1), "f.4")
  {%tbl_name}(14,4) = @str(se_alpha_beverages_boot, "f.4")
  {%tbl_name}(14,5) = @str(eng_beverages_pool.@tstats(1), "f.2")
  {%tbl_name}(14,6) = @str(2*(1-@ctdist(@abs(eng_beverages_pool.@tstats(1)), df_eng)), "f.4")
  {%tbl_name}(14,7) = @str(eng_beverages_pool.@coefs(2), "f.4")
  {%tbl_name}(14,8) = @str(eng_beverages_pool.@stderrs(2), "f.4")
  {%tbl_name}(14,9) = @str(se_beta_beverages_boot, "f.4")
  {%tbl_name}(14,10) = @str(eng_beverages_pool.@tstats(2), "f.2")
  {%tbl_name}(14,11) = @str(2*(1-@ctdist(@abs(eng_beverages_pool.@tstats(2)), df_eng)), "f.4")
  {%tbl_name}(14,12) = @str(eng_beverages_pool.@r2, "f.4")
  {%tbl_name}(14,13) = @str(eta_beverages, "f.3")
  {%tbl_name}(14,14) = @str(se_eta_beverages, "f.4")
  {%tbl_name}(14,15) = @str(t_eta_beverages, "f.2")
  {%tbl_name}(14,16) = @str(p_eta_beverages, "f.4")

  ' Row 15: Alcohol (Recovered via adding-up constraints)
  {%tbl_name}(15,1) = "Alcohol (Recovered)"
  {%tbl_name}(15,2) = @str(alpha_alcohol_recovered, "f.4")
  {%tbl_name}(15,3) = @str(se_alpha_alcohol_recovered, "f.4")
  {%tbl_name}(15,4) = @str(se_alpha_alcohol_boot, "f.4")
  {%tbl_name}(15,5) = @str(t_alpha_alcohol_recovered, "f.2")
  {%tbl_name}(15,6) = @str(p_alpha_alcohol_recovered, "f.4")
  {%tbl_name}(15,7) = @str(beta_alcohol_recovered, "f.4")
  {%tbl_name}(15,8) = @str(se_beta_alcohol_recovered, "f.4")
  {%tbl_name}(15,9) = @str(se_beta_alcohol_boot, "f.4")
  {%tbl_name}(15,10) = @str(t_beta_alcohol_recovered, "f.2")
  {%tbl_name}(15,11) = @str(p_beta_alcohol_recovered, "f.4")
  {%tbl_name}(15,12) = "—"
  {%tbl_name}(15,13) = @str(eta_alcohol_recovered, "f.3")
  {%tbl_name}(15,14) = @str(se_eta_alcohol_recovered, "f.4")
  {%tbl_name}(15,15) = @str(t_eta_alcohol_recovered, "f.2")
  {%tbl_name}(15,16) = @str(p_eta_alcohol_recovered, "f.4")

  ' Row 16: Alcohol (Direct Estimation)
  {%tbl_name}(16,1) = "Alcohol (Direct)"
  {%tbl_name}(16,2) = @str(alpha_alcohol_direct, "f.4")
  {%tbl_name}(16,3) = @str(se_alpha_alcohol_direct, "f.4")
  {%tbl_name}(16,4) = @str(se_alpha_alcohol_boot, "f.4")
  {%tbl_name}(16,5) = @str(t_alpha_alcohol_direct, "f.2")
  {%tbl_name}(16,6) = @str(p_alpha_alcohol_direct, "f.4")
  {%tbl_name}(16,7) = @str(beta_alcohol_direct, "f.4")
  {%tbl_name}(16,8) = @str(se_beta_alcohol_direct, "f.4")
  {%tbl_name}(16,9) = @str(se_beta_alcohol_boot, "f.4")
  {%tbl_name}(16,10) = @str(t_beta_alcohol_direct, "f.2")
  {%tbl_name}(16,11) = @str(p_beta_alcohol_direct, "f.4")
  {%tbl_name}(16,12) = @str(eng_alcohol_pool.@r2, "f.4")
  {%tbl_name}(16,13) = @str(eta_alcohol_direct, "f.3")
  {%tbl_name}(16,14) = @str(se_eta_alcohol_direct, "f.4")
  {%tbl_name}(16,15) = @str(t_eta_alcohol_direct, "f.2")
  {%tbl_name}(16,16) = @str(p_eta_alcohol_direct, "f.4")

  ' Footnotes
  {%tbl_name}(18,1) = "Note: Two methods for alcohol shown:"
  {%tbl_name}(19,1) = "  (1) Recovered: Coefficients recovered via adding-up constraints (SUM(alpha_i) = 1, SUM(beta_i) = 0)."
  {%tbl_name}(20,1) = "      Standard errors calculated using variance summation of independent OLS estimates. R² not applicable."
  {%tbl_name}(21,1) = "  (2) Direct: Coefficients directly estimated from OLS regression of alcohol_w on logMP."
  {%tbl_name}(22,1) = "Income elasticity = 1 + (beta_i / mean(w_i)). Values > 1 indicate luxury goods; < 1 indicate necessities."
  {%tbl_name}(23,1) = "Bootstrap SE(α), SE(β), SE(η) calculated using wild residual bootstrap (Rademacher multiplier, " + @str(!nboot, "f.0") + " replications)."
  {%tbl_name}(24,1) = "Bootstrap SE = standard deviation of coefficients/elasticities across bootstrap replications."

next

' Restore pooled sample for subsequent analysis
smpl @all if year=2017 or year=2021

' Extract beta coefficients from pooled sample for use in Section 5
' Use directly estimated alcohol (not recovered) for Rotterdam system estimation
scalar beta_staples    = eng_staples_pool.@coefs(2)
scalar beta_meat       = eng_meat_pool.@coefs(2)
scalar beta_fish       = eng_fish_pool.@coefs(2)
scalar beta_milk       = eng_milk_pool.@coefs(2)
scalar beta_oils       = eng_oils_pool.@coefs(2)
scalar beta_fruits     = eng_fruits_pool.@coefs(2)
scalar beta_vegetables = eng_vegetables_pool.@coefs(2)
scalar beta_other      = eng_other_pool.@coefs(2)
scalar beta_sweets     = eng_sweets_pool.@coefs(2)
scalar beta_beverages  = eng_beverages_pool.@coefs(2)
scalar beta_alcohol    = eng_alcohol_pool.@coefs(2)


'===========================================================
' SECTION 4.2: FITTED SHARES AND ENGEL CURVE PLOTS
'===========================================================
' This section computes fitted budget shares using Engel curve parameters
' and generates two types of scatter plots:
'   Plot Type 1: Fitted shares (w_hat) vs Real Expenditure (M/P)
'   Plot Type 2: Fitted shares (w_hat) vs GDP per capita PPP
'
' Uses POOLED Engel curve coefficients (alpha, beta) from Section 4
' The fitted share formula: w_hat_i = alpha_i + beta_i * logMP
'
' Note: Since we use pooled estimation, the same alpha and beta apply
' to both 2017 and 2021 observations.
'===========================================================

smpl @all if year=2017 or year=2021

'-----------------------------------------------------------
' 4.2.1 Extract Alpha and Beta from Pooled Engel Curves
'-----------------------------------------------------------
' Extract intercepts (alpha_i) from pooled Engel curve equations
scalar alpha_staples    = eng_staples_pool.@coefs(1)
scalar alpha_meat       = eng_meat_pool.@coefs(1)
scalar alpha_fish       = eng_fish_pool.@coefs(1)
scalar alpha_milk       = eng_milk_pool.@coefs(1)
scalar alpha_oils       = eng_oils_pool.@coefs(1)
scalar alpha_fruits     = eng_fruits_pool.@coefs(1)
scalar alpha_vegetables = eng_vegetables_pool.@coefs(1)
scalar alpha_other      = eng_other_pool.@coefs(1)
scalar alpha_sweets     = eng_sweets_pool.@coefs(1)
scalar alpha_beverages  = eng_beverages_pool.@coefs(1)
scalar alpha_alcohol    = eng_alcohol_pool.@coefs(1)

'-----------------------------------------------------------
' 4.2.2 Compute Fitted Budget Shares
'-----------------------------------------------------------
' Fitted shares: w_hat_i = alpha_i + beta_i * logMP
' These represent the predicted budget shares along the Engel curve

series staples_fitted    = alpha_staples    + beta_staples    * logMP
series meat_fitted       = alpha_meat       + beta_meat       * logMP
series fish_fitted       = alpha_fish       + beta_fish       * logMP
series milk_fitted       = alpha_milk       + beta_milk       * logMP
series oils_fitted       = alpha_oils       + beta_oils       * logMP
series fruits_fitted     = alpha_fruits     + beta_fruits     * logMP
series vegetables_fitted = alpha_vegetables + beta_vegetables * logMP
series other_fitted      = alpha_other      + beta_other      * logMP
series sweets_fitted     = alpha_sweets     + beta_sweets     * logMP
series beverages_fitted  = alpha_beverages  + beta_beverages  * logMP
series alcohol_fitted    = alpha_alcohol    + beta_alcohol    * logMP

' Check fitted shares sum (should be approximately 1)
series fitted_sum = staples_fitted + meat_fitted + fish_fitted + milk_fitted + oils_fitted + fruits_fitted + vegetables_fitted + other_fitted + sweets_fitted + beverages_fitted + alcohol_fitted

' Real expenditure for x-axis (M/P = exp(logMP))
series real_exp = @exp(logMP)

'-----------------------------------------------------------
' 4.2.3 PLOT TYPE 1 - Fitted Shares vs Real Expenditure
'-----------------------------------------------------------
' Scatter plots: w_hat vs M/P (real expenditure per capita)
' Individual graphs for each food commodity, then merge into 3-column grid

' Delete existing graphs to avoid "already exists" errors
delete(noerr) plot_engel_staples_realexp plot_engel_meat_realexp plot_engel_fish_realexp plot_engel_milk_realexp plot_engel_oils_realexp plot_engel_fruits_realexp plot_engel_vegetables_realexp plot_engel_other_realexp plot_engel_sweets_realexp plot_engel_beverages_realexp plot_engel_alcohol_realexp plot_engel_fitted_vs_realexp

' Individual scatter plots for each food (2017 and 2021 combined)
graph plot_engel_staples_realexp.scat real_exp staples_fitted
plot_engel_staples_realexp.addtext(t) "Staples"
plot_engel_staples_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_staples_realexp.addtext(l) "Fitted Share"
plot_engel_staples_realexp.options gridl

graph plot_engel_meat_realexp.scat real_exp meat_fitted
plot_engel_meat_realexp.addtext(t) "Meat"
plot_engel_meat_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_meat_realexp.addtext(l) "Fitted Share"
plot_engel_meat_realexp.options gridl

graph plot_engel_fish_realexp.scat real_exp fish_fitted
plot_engel_fish_realexp.addtext(t) "Fish"
plot_engel_fish_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_fish_realexp.addtext(l) "Fitted Share"
plot_engel_fish_realexp.options gridl

graph plot_engel_milk_realexp.scat real_exp milk_fitted
plot_engel_milk_realexp.addtext(t) "Milk"
plot_engel_milk_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_milk_realexp.addtext(l) "Fitted Share"
plot_engel_milk_realexp.options gridl

graph plot_engel_oils_realexp.scat real_exp oils_fitted
plot_engel_oils_realexp.addtext(t) "Oils"
plot_engel_oils_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_oils_realexp.addtext(l) "Fitted Share"
plot_engel_oils_realexp.options gridl

graph plot_engel_fruits_realexp.scat real_exp fruits_fitted
plot_engel_fruits_realexp.addtext(t) "Fruits"
plot_engel_fruits_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_fruits_realexp.addtext(l) "Fitted Share"
plot_engel_fruits_realexp.options gridl

graph plot_engel_vegetables_realexp.scat real_exp vegetables_fitted
plot_engel_vegetables_realexp.addtext(t) "Vegetables"
plot_engel_vegetables_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_vegetables_realexp.addtext(l) "Fitted Share"
plot_engel_vegetables_realexp.options gridl

graph plot_engel_other_realexp.scat real_exp other_fitted
plot_engel_other_realexp.addtext(t) "Other Foods"
plot_engel_other_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_other_realexp.addtext(l) "Fitted Share"
plot_engel_other_realexp.options gridl

graph plot_engel_sweets_realexp.scat real_exp sweets_fitted
plot_engel_sweets_realexp.addtext(t) "Sweets"
plot_engel_sweets_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_sweets_realexp.addtext(l) "Fitted Share"
plot_engel_sweets_realexp.options gridl

graph plot_engel_beverages_realexp.scat real_exp beverages_fitted
plot_engel_beverages_realexp.addtext(t) "Beverages"
plot_engel_beverages_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_beverages_realexp.addtext(l) "Fitted Share"
plot_engel_beverages_realexp.options gridl

graph plot_engel_alcohol_realexp.scat real_exp alcohol_fitted
plot_engel_alcohol_realexp.addtext(t) "Alcohol"
plot_engel_alcohol_realexp.addtext(b) "Real Expenditure per Capita"
plot_engel_alcohol_realexp.addtext(l) "Fitted Share"
plot_engel_alcohol_realexp.options gridl

' Merge individual graphs into 3-column grid (4 rows x 3 columns = 12 panels, last panel empty)
graph plot_engel_fitted_vs_realexp.merge plot_engel_staples_realexp plot_engel_meat_realexp plot_engel_fish_realexp plot_engel_milk_realexp plot_engel_oils_realexp plot_engel_fruits_realexp plot_engel_vegetables_realexp plot_engel_other_realexp plot_engel_sweets_realexp plot_engel_beverages_realexp plot_engel_alcohol_realexp
plot_engel_fitted_vs_realexp.align(3, 1, a)
plot_engel_fitted_vs_realexp.addtext(t, font(Arial, 14, b)) "Fitted Budget Shares vs Real Expenditure (M/P)"
show plot_engel_fitted_vs_realexp

'-----------------------------------------------------------
' 4.2.4 PLOT TYPE 2 - Fitted Shares vs GDP per Capita PPP
'-----------------------------------------------------------
' Scatter plots: w_hat vs GDP per capita PPP
' Individual graphs for each food, then merge into 3-column grid

' Delete existing graphs to avoid "already exists" errors
delete(noerr) plot_engel_staples_gdp plot_engel_meat_gdp plot_engel_fish_gdp plot_engel_milk_gdp plot_engel_oils_gdp plot_engel_fruits_gdp plot_engel_vegetables_gdp plot_engel_other_gdp plot_engel_sweets_gdp plot_engel_beverages_gdp plot_engel_alcohol_gdp plot_engel_fitted_vs_gdp

' Individual scatter plots for each food vs GDP per capita
graph plot_engel_staples_gdp.scat gdppercapppp staples_fitted
plot_engel_staples_gdp.addtext(t) "Staples"
plot_engel_staples_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_staples_gdp.addtext(l) "Fitted Share"
plot_engel_staples_gdp.options gridl

graph plot_engel_meat_gdp.scat gdppercapppp meat_fitted
plot_engel_meat_gdp.addtext(t) "Meat"
plot_engel_meat_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_meat_gdp.addtext(l) "Fitted Share"
plot_engel_meat_gdp.options gridl

graph plot_engel_fish_gdp.scat gdppercapppp fish_fitted
plot_engel_fish_gdp.addtext(t) "Fish"
plot_engel_fish_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_fish_gdp.addtext(l) "Fitted Share"
plot_engel_fish_gdp.options gridl

graph plot_engel_milk_gdp.scat gdppercapppp milk_fitted
plot_engel_milk_gdp.addtext(t) "Milk"
plot_engel_milk_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_milk_gdp.addtext(l) "Fitted Share"
plot_engel_milk_gdp.options gridl

graph plot_engel_oils_gdp.scat gdppercapppp oils_fitted
plot_engel_oils_gdp.addtext(t) "Oils"
plot_engel_oils_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_oils_gdp.addtext(l) "Fitted Share"
plot_engel_oils_gdp.options gridl

graph plot_engel_fruits_gdp.scat gdppercapppp fruits_fitted
plot_engel_fruits_gdp.addtext(t) "Fruits"
plot_engel_fruits_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_fruits_gdp.addtext(l) "Fitted Share"
plot_engel_fruits_gdp.options gridl

graph plot_engel_vegetables_gdp.scat gdppercapppp vegetables_fitted
plot_engel_vegetables_gdp.addtext(t) "Vegetables"
plot_engel_vegetables_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_vegetables_gdp.addtext(l) "Fitted Share"
plot_engel_vegetables_gdp.options gridl

graph plot_engel_other_gdp.scat gdppercapppp other_fitted
plot_engel_other_gdp.addtext(t) "Other Foods"
plot_engel_other_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_other_gdp.addtext(l) "Fitted Share"
plot_engel_other_gdp.options gridl

graph plot_engel_sweets_gdp.scat gdppercapppp sweets_fitted
plot_engel_sweets_gdp.addtext(t) "Sweets"
plot_engel_sweets_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_sweets_gdp.addtext(l) "Fitted Share"
plot_engel_sweets_gdp.options gridl

graph plot_engel_beverages_gdp.scat gdppercapppp beverages_fitted
plot_engel_beverages_gdp.addtext(t) "Beverages"
plot_engel_beverages_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_beverages_gdp.addtext(l) "Fitted Share"
plot_engel_beverages_gdp.options gridl

graph plot_engel_alcohol_gdp.scat gdppercapppp alcohol_fitted
plot_engel_alcohol_gdp.addtext(t) "Alcohol"
plot_engel_alcohol_gdp.addtext(b) "GDP per Capita (PPP, USD)"
plot_engel_alcohol_gdp.addtext(l) "Fitted Share"
plot_engel_alcohol_gdp.options gridl

' Merge individual graphs into 3-column grid (4 rows x 3 columns = 12 panels, last panel empty)
graph plot_engel_fitted_vs_gdp.merge plot_engel_staples_gdp plot_engel_meat_gdp plot_engel_fish_gdp plot_engel_milk_gdp plot_engel_oils_gdp plot_engel_fruits_gdp plot_engel_vegetables_gdp plot_engel_other_gdp plot_engel_sweets_gdp plot_engel_beverages_gdp plot_engel_alcohol_gdp
plot_engel_fitted_vs_gdp.align(3, 1, a)
plot_engel_fitted_vs_gdp.addtext(t, font(Arial, 14, b)) "Fitted Budget Shares vs GDP per Capita (PPP)"
show plot_engel_fitted_vs_gdp

'-----------------------------------------------------------
' 4.2.5 Summary Table of Fitted Share Statistics
'-----------------------------------------------------------
' Create a table summarizing fitted share statistics

table(15, 7) table_fitted_summary
table_fitted_summary(1, 1) = "Fitted Budget Shares Summary"
table_fitted_summary(2, 1) = "Pooled Sample (2017 & 2021)"
table_fitted_summary(3, 1) = " "
table_fitted_summary(4, 1) = "Food Item"
table_fitted_summary(4, 2) = "Alpha"
table_fitted_summary(4, 3) = "Beta"
table_fitted_summary(4, 4) = "Mean Fitted"
table_fitted_summary(4, 5) = "Std Dev"
table_fitted_summary(4, 6) = "Min Fitted"
table_fitted_summary(4, 7) = "Max Fitted"

table_fitted_summary(5, 1) = "Staples"
table_fitted_summary(5, 2) = @str(alpha_staples, "f.4")
table_fitted_summary(5, 3) = @str(beta_staples, "f.4")
table_fitted_summary(5, 4) = @str(@mean(staples_fitted), "f.4")
table_fitted_summary(5, 5) = @str(@stdev(staples_fitted), "f.4")
table_fitted_summary(5, 6) = @str(@min(staples_fitted), "f.4")
table_fitted_summary(5, 7) = @str(@max(staples_fitted), "f.4")

table_fitted_summary(6, 1) = "Meat"
table_fitted_summary(6, 2) = @str(alpha_meat, "f.4")
table_fitted_summary(6, 3) = @str(beta_meat, "f.4")
table_fitted_summary(6, 4) = @str(@mean(meat_fitted), "f.4")
table_fitted_summary(6, 5) = @str(@stdev(meat_fitted), "f.4")
table_fitted_summary(6, 6) = @str(@min(meat_fitted), "f.4")
table_fitted_summary(6, 7) = @str(@max(meat_fitted), "f.4")

table_fitted_summary(7, 1) = "Fish"
table_fitted_summary(7, 2) = @str(alpha_fish, "f.4")
table_fitted_summary(7, 3) = @str(beta_fish, "f.4")
table_fitted_summary(7, 4) = @str(@mean(fish_fitted), "f.4")
table_fitted_summary(7, 5) = @str(@stdev(fish_fitted), "f.4")
table_fitted_summary(7, 6) = @str(@min(fish_fitted), "f.4")
table_fitted_summary(7, 7) = @str(@max(fish_fitted), "f.4")

table_fitted_summary(8, 1) = "Milk"
table_fitted_summary(8, 2) = @str(alpha_milk, "f.4")
table_fitted_summary(8, 3) = @str(beta_milk, "f.4")
table_fitted_summary(8, 4) = @str(@mean(milk_fitted), "f.4")
table_fitted_summary(8, 5) = @str(@stdev(milk_fitted), "f.4")
table_fitted_summary(8, 6) = @str(@min(milk_fitted), "f.4")
table_fitted_summary(8, 7) = @str(@max(milk_fitted), "f.4")

table_fitted_summary(9, 1) = "Oils"
table_fitted_summary(9, 2) = @str(alpha_oils, "f.4")
table_fitted_summary(9, 3) = @str(beta_oils, "f.4")
table_fitted_summary(9, 4) = @str(@mean(oils_fitted), "f.4")
table_fitted_summary(9, 5) = @str(@stdev(oils_fitted), "f.4")
table_fitted_summary(9, 6) = @str(@min(oils_fitted), "f.4")
table_fitted_summary(9, 7) = @str(@max(oils_fitted), "f.4")

table_fitted_summary(10, 1) = "Fruits"
table_fitted_summary(10, 2) = @str(alpha_fruits, "f.4")
table_fitted_summary(10, 3) = @str(beta_fruits, "f.4")
table_fitted_summary(10, 4) = @str(@mean(fruits_fitted), "f.4")
table_fitted_summary(10, 5) = @str(@stdev(fruits_fitted), "f.4")
table_fitted_summary(10, 6) = @str(@min(fruits_fitted), "f.4")
table_fitted_summary(10, 7) = @str(@max(fruits_fitted), "f.4")

table_fitted_summary(11, 1) = "Vegetables"
table_fitted_summary(11, 2) = @str(alpha_vegetables, "f.4")
table_fitted_summary(11, 3) = @str(beta_vegetables, "f.4")
table_fitted_summary(11, 4) = @str(@mean(vegetables_fitted), "f.4")
table_fitted_summary(11, 5) = @str(@stdev(vegetables_fitted), "f.4")
table_fitted_summary(11, 6) = @str(@min(vegetables_fitted), "f.4")
table_fitted_summary(11, 7) = @str(@max(vegetables_fitted), "f.4")

table_fitted_summary(12, 1) = "Other"
table_fitted_summary(12, 2) = @str(alpha_other, "f.4")
table_fitted_summary(12, 3) = @str(beta_other, "f.4")
table_fitted_summary(12, 4) = @str(@mean(other_fitted), "f.4")
table_fitted_summary(12, 5) = @str(@stdev(other_fitted), "f.4")
table_fitted_summary(12, 6) = @str(@min(other_fitted), "f.4")
table_fitted_summary(12, 7) = @str(@max(other_fitted), "f.4")

table_fitted_summary(13, 1) = "Sweets"
table_fitted_summary(13, 2) = @str(alpha_sweets, "f.4")
table_fitted_summary(13, 3) = @str(beta_sweets, "f.4")
table_fitted_summary(13, 4) = @str(@mean(sweets_fitted), "f.4")
table_fitted_summary(13, 5) = @str(@stdev(sweets_fitted), "f.4")
table_fitted_summary(13, 6) = @str(@min(sweets_fitted), "f.4")
table_fitted_summary(13, 7) = @str(@max(sweets_fitted), "f.4")

table_fitted_summary(14, 1) = "Beverages"
table_fitted_summary(14, 2) = @str(alpha_beverages, "f.4")
table_fitted_summary(14, 3) = @str(beta_beverages, "f.4")
table_fitted_summary(14, 4) = @str(@mean(beverages_fitted), "f.4")
table_fitted_summary(14, 5) = @str(@stdev(beverages_fitted), "f.4")
table_fitted_summary(14, 6) = @str(@min(beverages_fitted), "f.4")
table_fitted_summary(14, 7) = @str(@max(beverages_fitted), "f.4")

table_fitted_summary(15, 1) = "Alcohol"
table_fitted_summary(15, 2) = @str(alpha_alcohol, "f.4")
table_fitted_summary(15, 3) = @str(beta_alcohol, "f.4")
table_fitted_summary(15, 4) = @str(@mean(alcohol_fitted), "f.4")
table_fitted_summary(15, 5) = @str(@stdev(alcohol_fitted), "f.4")
table_fitted_summary(15, 6) = @str(@min(alcohol_fitted), "f.4")
table_fitted_summary(15, 7) = @str(@max(alcohol_fitted), "f.4")

show table_fitted_summary


'===========================================================
' SECTION 5: LEVELS ESTIMATES (POOLED)
'===========================================================
' Variable mapping for demand system estimation:
'   Budget shares:    staples_w, meat_w, ..., alcohol_w
'   Log prices:       ln_staples_p, ln_meat_p, ..., ln_alcohol_p
'   Log quantities:   ln_staples_q, ln_meat_q, ..., ln_alcohol_q
'   Quantity index:   logQ

'----------------------------
' 5.1 Budget Share Means
'----------------------------
' Compute cross-country (sample) mean budget shares
' These are used to calculate theta coefficients and evaluate elasticities
scalar w_staples    = @mean(staples_w)
scalar w_meat       = @mean(meat_w)
scalar w_fish       = @mean(fish_w)
scalar w_milk       = @mean(milk_w)
scalar w_oils       = @mean(oils_w)
scalar w_fruits     = @mean(fruits_w)
scalar w_vegetables = @mean(vegetables_w)
scalar w_other      = @mean(other_w)
scalar w_sweets     = @mean(sweets_w)
scalar w_beverages  = @mean(beverages_w)
scalar w_alcohol    = @mean(alcohol_w)

'----------------------------
' 5.2 Theta Coefficients
'----------------------------
' Calculate theta coefficients: theta_i = w_i + beta_i
' In the Rotterdam model, theta represents the marginal budget share
' theta_i measures the change in expenditure share when real income changes
scalar theta_staples    = w_staples    + beta_staples
scalar theta_meat       = w_meat       + beta_meat
scalar theta_fish       = w_fish       + beta_fish
scalar theta_milk       = w_milk       + beta_milk
scalar theta_oils       = w_oils       + beta_oils
scalar theta_fruits     = w_fruits     + beta_fruits
scalar theta_vegetables = w_vegetables + beta_vegetables
scalar theta_other      = w_other      + beta_other
scalar theta_sweets     = w_sweets     + beta_sweets
scalar theta_beverages  = w_beverages  + beta_beverages
scalar theta_alcohol    = w_alcohol    + beta_alcohol

'----------------------------
' 5.3 Composite Price Index
'----------------------------
' Construct Frisch price index: Pp = SUM(theta_i  x  ln p_i)
' This index uses marginal budget shares instead of actual shares
' Note: Alcohol theta enters through this index even though alcohol is the omitted good
series Pp =  theta_staples*ln_staples_p + theta_meat*ln_meat_p  + theta_fish*ln_fish_p  + theta_milk*ln_milk_p + theta_oils*ln_oils_p _
           + theta_fruits*ln_fruits_p + theta_vegetables*ln_vegetables_p + theta_other*ln_other_p + theta_sweets*ln_sweets_p _
           + theta_beverages*ln_beverages_p + theta_alcohol*ln_alcohol_p

'----------------------------
' 5.4 LHS Variables - Relative Quantities
'----------------------------
' Create left-hand side variables for Rotterdam model (relative quantity form)
' LHS: w_i  x  (ln q_i - ln Q) = w_i  x  ln(q_i/Q)
' This represents the budget-share weighted deviation of good i's quantity from the aggregate
series lhs_staples    = staples_w    * (ln_staples_q    - logQ)
series lhs_meat       = meat_w       * (ln_meat_q       - logQ)
series lhs_fish       = fish_w       * (ln_fish_q       - logQ)
series lhs_milk       = milk_w       * (ln_milk_q       - logQ)
series lhs_oils       = oils_w       * (ln_oils_q       - logQ)
series lhs_fruits     = fruits_w     * (ln_fruits_q     - logQ)
series lhs_vegetables = vegetables_w * (ln_vegetables_q - logQ)
series lhs_other      = other_w      * (ln_other_q      - logQ)
series lhs_sweets     = sweets_w     * (ln_sweets_q     - logQ)
series lhs_beverages  = beverages_w  * (ln_beverages_q  - logQ)
series lhs_alcohol    = alcohol_w    * (ln_alcohol_q    - logQ)

'----------------------------
' 5.5 LHS Variables - Absolute Quantities
'----------------------------
' Create alternative LHS variables (absolute quantity form)
' LHS: w_i  x  ln q_i
' This form is used in unrestricted demand system estimation
series lhs_abs_staples    = staples_w    * ln_staples_q
series lhs_abs_meat       = meat_w       * ln_meat_q
series lhs_abs_fish       = fish_w       * ln_fish_q
series lhs_abs_milk       = milk_w       * ln_milk_q
series lhs_abs_oils       = oils_w       * ln_oils_q
series lhs_abs_fruits     = fruits_w     * ln_fruits_q
series lhs_abs_vegetables = vegetables_w * ln_vegetables_q
series lhs_abs_other      = other_w      * ln_other_q
series lhs_abs_sweets     = sweets_w     * ln_sweets_q
series lhs_abs_beverages  = beverages_w  * ln_beverages_q
series lhs_abs_alcohol    = alcohol_w    * ln_alcohol_q


'===========================================================
' SECTION 6: UNRESTRICTED DEMAND SYSTEMS
'===========================================================

'----------------------------
' 6.1 Unrestricted with Absolute Quantities - LOOP SETUP
'----------------------------
' Estimate unrestricted absolute quantity model for multiple sample selections:
'   1. Low Expenditure (Q1 & Q2)
'   2. High Expenditure (Q3 & Q4)
'   3. Pooled (2017 & 2021)

!n_samples_unrest = 3

' Create string vectors for system names and labels
svector(!n_samples_unrest) system_name_unrest_abs
svector(!n_samples_unrest) sample_label_unrest

' Define system names for each sample
system_name_unrest_abs(1) = "Unrest_Absolute_low_exp"
system_name_unrest_abs(2) = "Unrest_Absolute_high_exp"
system_name_unrest_abs(3) = "Unrest_Absolute_pooled"

' Define labels for table titles
sample_label_unrest(1) = "Low Expenditure (Q1 & Q2)"
sample_label_unrest(2) = "High Expenditure (Q3 & Q4)"
sample_label_unrest(3) = "Pooled (2017 & 2021)"

' Define coefficient suffix for each sample (used for table naming in Section 6)
' Note: coef_suffix_homog is also defined in Section 7; define it here before first use
svector(!n_samples_unrest) coef_suffix_homog
coef_suffix_homog(1) = "low_exp"
coef_suffix_homog(2) = "high_exp"
coef_suffix_homog(3) = "pooled"


'===========================================================
' BEGIN LOOP: Estimate Unrestricted Absolute model for each sample
'===========================================================

for !s = 1 to !n_samples_unrest

  '-----------------------------------------------------------
  ' 6.1.1: Set sample selection
  '-----------------------------------------------------------
  
  if !s = 1 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !s = 2 then
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      if !s = 3 then
        smpl @all if year=2017 or year=2021
      endif
    endif
  endif

  '-----------------------------------------------------------
  ' 6.1.2: Estimate individual LS equations
  '-----------------------------------------------------------
  ' Specification: w_i  x  ln q_i = alpha_i + b_i  x  ln Q + SUM pi_ij  x  ln p_j + e_i
  ' Note: Matches theoretical absolute quantity specification
  '
  ' Coefficient numbering for EACH equation:
  '   c(1)        - Intercept (alpha_i)
  '   c(2)        - Income effect (b_i)
  '   c(3)-c(13)  - Price effects (pi_i1 to pi_i11)
  
  ' Create vector of LHS variable names
  svector(11) lhs_abs_names
  lhs_abs_names(1) = "lhs_abs_staples"
  lhs_abs_names(2) = "lhs_abs_meat"
  lhs_abs_names(3) = "lhs_abs_fish"
  lhs_abs_names(4) = "lhs_abs_milk"
  lhs_abs_names(5) = "lhs_abs_oils"
  lhs_abs_names(6) = "lhs_abs_fruits"
  lhs_abs_names(7) = "lhs_abs_vegetables"
  lhs_abs_names(8) = "lhs_abs_other"
  lhs_abs_names(9) = "lhs_abs_sweets"
  lhs_abs_names(10) = "lhs_abs_beverages"
  lhs_abs_names(11) = "lhs_abs_alcohol"
  
  ' Matrix to store coefficients: 11 commodities x 13 parameters
  matrix(11, 13) coef_abs
  
  ' Loop through each commodity and estimate individual LS equation
  for !i = 1 to 11
    %lhs = lhs_abs_names(!i)
    
    ' Estimate equation
    equation eq_abs_{%lhs}.ls {%lhs} c logQ ln_staples_p ln_meat_p ln_fish_p ln_milk_p ln_oils_p ln_fruits_p ln_vegetables_p ln_other_p ln_sweets_p ln_beverages_p ln_alcohol_p
    
    ' Store coefficients
    coef_abs(!i, 1) = eq_abs_{%lhs}.@coefs(1)   ' Intercept
    coef_abs(!i, 2) = eq_abs_{%lhs}.@coefs(2)   ' Income
    for !j = 1 to 11
      coef_abs(!i, !j+2) = eq_abs_{%lhs}.@coefs(!j+2)  ' Prices
    next
  next

  '-----------------------------------------------------------
  ' 6.1.3: Bootstrap Standard Errors for Unrestricted Absolute
  '-----------------------------------------------------------
  ' WILD RESIDUAL BOOTSTRAP for coefficient standard errors
  ' Uses common multiplier across equations to preserve correlation structure
  
  ' Manually calculate fitted values using stored coefficients
  ' Fitted = alpha + beta*logQ + sum(pi_ij * ln_p_j)
  series fit_abs_staples = coef_abs(1,1) + coef_abs(1,2)*logQ + coef_abs(1,3)*ln_staples_p + coef_abs(1,4)*ln_meat_p + coef_abs(1,5)*ln_fish_p + coef_abs(1,6)*ln_milk_p + coef_abs(1,7)*ln_oils_p + coef_abs(1,8)*ln_fruits_p + coef_abs(1,9)*ln_vegetables_p + coef_abs(1,10)*ln_other_p + coef_abs(1,11)*ln_sweets_p + coef_abs(1,12)*ln_beverages_p + coef_abs(1,13)*ln_alcohol_p
  
  series fit_abs_meat = coef_abs(2,1) + coef_abs(2,2)*logQ + coef_abs(2,3)*ln_staples_p + coef_abs(2,4)*ln_meat_p + coef_abs(2,5)*ln_fish_p + coef_abs(2,6)*ln_milk_p + coef_abs(2,7)*ln_oils_p + coef_abs(2,8)*ln_fruits_p + coef_abs(2,9)*ln_vegetables_p + coef_abs(2,10)*ln_other_p + coef_abs(2,11)*ln_sweets_p + coef_abs(2,12)*ln_beverages_p + coef_abs(2,13)*ln_alcohol_p
  
  series fit_abs_fish = coef_abs(3,1) + coef_abs(3,2)*logQ + coef_abs(3,3)*ln_staples_p + coef_abs(3,4)*ln_meat_p + coef_abs(3,5)*ln_fish_p + coef_abs(3,6)*ln_milk_p + coef_abs(3,7)*ln_oils_p + coef_abs(3,8)*ln_fruits_p + coef_abs(3,9)*ln_vegetables_p + coef_abs(3,10)*ln_other_p + coef_abs(3,11)*ln_sweets_p + coef_abs(3,12)*ln_beverages_p + coef_abs(3,13)*ln_alcohol_p
  
  series fit_abs_milk = coef_abs(4,1) + coef_abs(4,2)*logQ + coef_abs(4,3)*ln_staples_p + coef_abs(4,4)*ln_meat_p + coef_abs(4,5)*ln_fish_p + coef_abs(4,6)*ln_milk_p + coef_abs(4,7)*ln_oils_p + coef_abs(4,8)*ln_fruits_p + coef_abs(4,9)*ln_vegetables_p + coef_abs(4,10)*ln_other_p + coef_abs(4,11)*ln_sweets_p + coef_abs(4,12)*ln_beverages_p + coef_abs(4,13)*ln_alcohol_p
  
  series fit_abs_oils = coef_abs(5,1) + coef_abs(5,2)*logQ + coef_abs(5,3)*ln_staples_p + coef_abs(5,4)*ln_meat_p + coef_abs(5,5)*ln_fish_p + coef_abs(5,6)*ln_milk_p + coef_abs(5,7)*ln_oils_p + coef_abs(5,8)*ln_fruits_p + coef_abs(5,9)*ln_vegetables_p + coef_abs(5,10)*ln_other_p + coef_abs(5,11)*ln_sweets_p + coef_abs(5,12)*ln_beverages_p + coef_abs(5,13)*ln_alcohol_p
  
  series fit_abs_fruits = coef_abs(6,1) + coef_abs(6,2)*logQ + coef_abs(6,3)*ln_staples_p + coef_abs(6,4)*ln_meat_p + coef_abs(6,5)*ln_fish_p + coef_abs(6,6)*ln_milk_p + coef_abs(6,7)*ln_oils_p + coef_abs(6,8)*ln_fruits_p + coef_abs(6,9)*ln_vegetables_p + coef_abs(6,10)*ln_other_p + coef_abs(6,11)*ln_sweets_p + coef_abs(6,12)*ln_beverages_p + coef_abs(6,13)*ln_alcohol_p
  
  series fit_abs_vegetables = coef_abs(7,1) + coef_abs(7,2)*logQ + coef_abs(7,3)*ln_staples_p + coef_abs(7,4)*ln_meat_p + coef_abs(7,5)*ln_fish_p + coef_abs(7,6)*ln_milk_p + coef_abs(7,7)*ln_oils_p + coef_abs(7,8)*ln_fruits_p + coef_abs(7,9)*ln_vegetables_p + coef_abs(7,10)*ln_other_p + coef_abs(7,11)*ln_sweets_p + coef_abs(7,12)*ln_beverages_p + coef_abs(7,13)*ln_alcohol_p
  
  series fit_abs_other = coef_abs(8,1) + coef_abs(8,2)*logQ + coef_abs(8,3)*ln_staples_p + coef_abs(8,4)*ln_meat_p + coef_abs(8,5)*ln_fish_p + coef_abs(8,6)*ln_milk_p + coef_abs(8,7)*ln_oils_p + coef_abs(8,8)*ln_fruits_p + coef_abs(8,9)*ln_vegetables_p + coef_abs(8,10)*ln_other_p + coef_abs(8,11)*ln_sweets_p + coef_abs(8,12)*ln_beverages_p + coef_abs(8,13)*ln_alcohol_p
  
  series fit_abs_sweets = coef_abs(9,1) + coef_abs(9,2)*logQ + coef_abs(9,3)*ln_staples_p + coef_abs(9,4)*ln_meat_p + coef_abs(9,5)*ln_fish_p + coef_abs(9,6)*ln_milk_p + coef_abs(9,7)*ln_oils_p + coef_abs(9,8)*ln_fruits_p + coef_abs(9,9)*ln_vegetables_p + coef_abs(9,10)*ln_other_p + coef_abs(9,11)*ln_sweets_p + coef_abs(9,12)*ln_beverages_p + coef_abs(9,13)*ln_alcohol_p
  
  series fit_abs_beverages = coef_abs(10,1) + coef_abs(10,2)*logQ + coef_abs(10,3)*ln_staples_p + coef_abs(10,4)*ln_meat_p + coef_abs(10,5)*ln_fish_p + coef_abs(10,6)*ln_milk_p + coef_abs(10,7)*ln_oils_p + coef_abs(10,8)*ln_fruits_p + coef_abs(10,9)*ln_vegetables_p + coef_abs(10,10)*ln_other_p + coef_abs(10,11)*ln_sweets_p + coef_abs(10,12)*ln_beverages_p + coef_abs(10,13)*ln_alcohol_p
  
  series fit_abs_alcohol = coef_abs(11,1) + coef_abs(11,2)*logQ + coef_abs(11,3)*ln_staples_p + coef_abs(11,4)*ln_meat_p + coef_abs(11,5)*ln_fish_p + coef_abs(11,6)*ln_milk_p + coef_abs(11,7)*ln_oils_p + coef_abs(11,8)*ln_fruits_p + coef_abs(11,9)*ln_vegetables_p + coef_abs(11,10)*ln_other_p + coef_abs(11,11)*ln_sweets_p + coef_abs(11,12)*ln_beverages_p + coef_abs(11,13)*ln_alcohol_p
  
  ' Calculate residuals
  series res_abs_staples = lhs_abs_staples - fit_abs_staples
  series res_abs_meat = lhs_abs_meat - fit_abs_meat
  series res_abs_fish = lhs_abs_fish - fit_abs_fish
  series res_abs_milk = lhs_abs_milk - fit_abs_milk
  series res_abs_oils = lhs_abs_oils - fit_abs_oils
  series res_abs_fruits = lhs_abs_fruits - fit_abs_fruits
  series res_abs_vegetables = lhs_abs_vegetables - fit_abs_vegetables
  series res_abs_other = lhs_abs_other - fit_abs_other
  series res_abs_sweets = lhs_abs_sweets - fit_abs_sweets
  series res_abs_beverages = lhs_abs_beverages - fit_abs_beverages
  series res_abs_alcohol = lhs_abs_alcohol - fit_abs_alcohol
  
  ' Backup original LHS variables
  series lhs_abs_staples_orig    = lhs_abs_staples
  series lhs_abs_meat_orig       = lhs_abs_meat
  series lhs_abs_fish_orig       = lhs_abs_fish
  series lhs_abs_milk_orig       = lhs_abs_milk
  series lhs_abs_oils_orig       = lhs_abs_oils
  series lhs_abs_fruits_orig     = lhs_abs_fruits
  series lhs_abs_vegetables_orig = lhs_abs_vegetables
  series lhs_abs_other_orig      = lhs_abs_other
  series lhs_abs_sweets_orig     = lhs_abs_sweets
  series lhs_abs_beverages_orig  = lhs_abs_beverages
  series lhs_abs_alcohol_orig    = lhs_abs_alcohol
  
  ' Bootstrap loop
  !nboot = nboot_run
  matrix(11, 13) boot_se_abs  ' To store standard errors
  
  for !i = 1 to 11
    ' Create matrix to store bootstrap coefficients for this commodity
    matrix(!nboot, 13) boot_coefs_temp
    
    for !r = 1 to !nboot
      ' Generate wild multiplier (common across equations)
      series wild_abs = 2*(rnd>0.5) - 1
      
      ' Create bootstrap samples for all commodities
      series lhs_abs_staples    = fit_abs_staples    + res_abs_staples*wild_abs
      series lhs_abs_meat       = fit_abs_meat       + res_abs_meat*wild_abs
      series lhs_abs_fish       = fit_abs_fish       + res_abs_fish*wild_abs
      series lhs_abs_milk       = fit_abs_milk       + res_abs_milk*wild_abs
      series lhs_abs_oils       = fit_abs_oils       + res_abs_oils*wild_abs
      series lhs_abs_fruits     = fit_abs_fruits     + res_abs_fruits*wild_abs
      series lhs_abs_vegetables = fit_abs_vegetables + res_abs_vegetables*wild_abs
      series lhs_abs_other      = fit_abs_other      + res_abs_other*wild_abs
      series lhs_abs_sweets     = fit_abs_sweets     + res_abs_sweets*wild_abs
      series lhs_abs_beverages  = fit_abs_beverages  + res_abs_beverages*wild_abs
      series lhs_abs_alcohol    = fit_abs_alcohol    + res_abs_alcohol*wild_abs
      
      ' Re-estimate this commodity's equation
      %lhs = lhs_abs_names(!i)
      equation eq_abs_boot_{%lhs}.ls {%lhs} c logQ ln_staples_p ln_meat_p ln_fish_p ln_milk_p ln_oils_p ln_fruits_p ln_vegetables_p ln_other_p ln_sweets_p ln_beverages_p ln_alcohol_p
      
      ' Store coefficients
      boot_coefs_temp(!r, 1) = eq_abs_boot_{%lhs}.@coefs(1)
      boot_coefs_temp(!r, 2) = eq_abs_boot_{%lhs}.@coefs(2)
      for !j = 1 to 11
        boot_coefs_temp(!r, !j+2) = eq_abs_boot_{%lhs}.@coefs(!j+2)
      next
    next
    
    ' Calculate bootstrap SEs for this commodity
    for !k = 1 to 13
      boot_se_abs(!i, !k) = @stdev(@columnextract(boot_coefs_temp, !k))
    next
  next
  
  ' Restore original LHS series
  series lhs_abs_staples    = lhs_abs_staples_orig
  series lhs_abs_meat       = lhs_abs_meat_orig
  series lhs_abs_fish       = lhs_abs_fish_orig
  series lhs_abs_milk       = lhs_abs_milk_orig
  series lhs_abs_oils       = lhs_abs_oils_orig
  series lhs_abs_fruits     = lhs_abs_fruits_orig
  series lhs_abs_vegetables = lhs_abs_vegetables_orig
  series lhs_abs_other      = lhs_abs_other_orig
  series lhs_abs_sweets     = lhs_abs_sweets_orig
  series lhs_abs_beverages  = lhs_abs_beverages_orig
  series lhs_abs_alcohol    = lhs_abs_alcohol_orig
  
  '-----------------------------------------------------------
  ' 6.1.4: Create Results Table with Two Panels
  '-----------------------------------------------------------
  ' Table structure:
  '   Rows 1-3: Title and header info
  '   Row 4: Panel A header with column names
  '   Rows 5-15: Panel A coefficients (11 commodities)
  '   Row 16: Blank row
  '   Row 17: Panel B header with column names
  '   Rows 18-28: Panel B bootstrap SEs (11 commodities)
  
  %coef_suff = coef_suffix_homog(!s)
  %sample_label = sample_label_unrest(!s)
  
  table(28, 14) table_unrest_abs_{%coef_suff}
  
  ' Title and headers
  table_unrest_abs_{%coef_suff}(1, 1) = "Unrestricted Absolute Quantity Model: " + %sample_label
  table_unrest_abs_{%coef_suff}(2, 1) = "Specification: w_i × ln(q_i) = alpha_i + b_i × ln(Q) + SUM pi_ij × ln(p_j) + e_i"
  
  ' Panel A: Coefficient Estimates
  table_unrest_abs_{%coef_suff}(4, 1) = "PANEL A: COEFFICIENT ESTIMATES"
  table_unrest_abs_{%coef_suff}(4, 2) = "Commodity"
  table_unrest_abs_{%coef_suff}(4, 3) = "Alpha"
  table_unrest_abs_{%coef_suff}(4, 4) = "Beta"
  table_unrest_abs_{%coef_suff}(4, 5) = "P_Staples"
  table_unrest_abs_{%coef_suff}(4, 6) = "P_Meat"
  table_unrest_abs_{%coef_suff}(4, 7) = "P_Fish"
  table_unrest_abs_{%coef_suff}(4, 8) = "P_Milk"
  table_unrest_abs_{%coef_suff}(4, 9) = "P_Oils"
  table_unrest_abs_{%coef_suff}(4, 10) = "P_Fruits"
  table_unrest_abs_{%coef_suff}(4, 11) = "P_Vegetables"
  table_unrest_abs_{%coef_suff}(4, 12) = "P_Other"
  table_unrest_abs_{%coef_suff}(4, 13) = "P_Sweets"
  table_unrest_abs_{%coef_suff}(4, 14) = "P_Beverages"
  ' Note: P_Alcohol would be column 15 but we only have 14 columns, will extend
  
  ' Extend to 15 columns for alcohol price
  table_unrest_abs_{%coef_suff}.insertcol(last) 1
  table_unrest_abs_{%coef_suff}(4, 15) = "P_Alcohol"
  
  ' Fill Panel A with coefficients
  for !i = 1 to 11
    !row = !i + 4
    table_unrest_abs_{%coef_suff}(!row, 2) = food_names(!i)
    table_unrest_abs_{%coef_suff}(!row, 3) = @str(coef_abs(!i, 1), "f.4")
    table_unrest_abs_{%coef_suff}(!row, 4) = @str(coef_abs(!i, 2), "f.4")
    for !j = 1 to 11
      table_unrest_abs_{%coef_suff}(!row, !j+4) = @str(coef_abs(!i, !j+2), "f.4")
    next
  next
  
  ' Panel B: Bootstrap Standard Errors
  table_unrest_abs_{%coef_suff}(17, 1) = "PANEL B: BOOTSTRAP STANDARD ERRORS"
  table_unrest_abs_{%coef_suff}(17, 2) = "Commodity"
  table_unrest_abs_{%coef_suff}(17, 3) = "Alpha"
  table_unrest_abs_{%coef_suff}(17, 4) = "Beta"
  table_unrest_abs_{%coef_suff}(17, 5) = "P_Staples"
  table_unrest_abs_{%coef_suff}(17, 6) = "P_Meat"
  table_unrest_abs_{%coef_suff}(17, 7) = "P_Fish"
  table_unrest_abs_{%coef_suff}(17, 8) = "P_Milk"
  table_unrest_abs_{%coef_suff}(17, 9) = "P_Oils"
  table_unrest_abs_{%coef_suff}(17, 10) = "P_Fruits"
  table_unrest_abs_{%coef_suff}(17, 11) = "P_Vegetables"
  table_unrest_abs_{%coef_suff}(17, 12) = "P_Other"
  table_unrest_abs_{%coef_suff}(17, 13) = "P_Sweets"
  table_unrest_abs_{%coef_suff}(17, 14) = "P_Beverages"
  table_unrest_abs_{%coef_suff}(17, 15) = "P_Alcohol"
  
  ' Fill Panel B with bootstrap SEs
  for !i = 1 to 11
    !row = !i + 17
    table_unrest_abs_{%coef_suff}(!row, 2) = food_names(!i)
    table_unrest_abs_{%coef_suff}(!row, 3) = @str(boot_se_abs(!i, 1), "f.4")
    table_unrest_abs_{%coef_suff}(!row, 4) = @str(boot_se_abs(!i, 2), "f.4")
    for !j = 1 to 11
      table_unrest_abs_{%coef_suff}(!row, !j+4) = @str(boot_se_abs(!i, !j+2), "f.4")
    next
  next

next

' Restore pooled sample for subsequent analysis
smpl @all if year=2017 or year=2021

'----------------------------
' 6.2 Unrestricted with Relative Quantities - LOOP SETUP
'----------------------------
' Estimate unrestricted relative quantity model for multiple sample selections:
'   1. Low Expenditure (Q1 & Q2)
'   2. High Expenditure (Q3 & Q4)
'   3. Pooled (2017 & 2021)

!n_samples_unrest_rel = 3

' Create string vectors for system names
svector(!n_samples_unrest_rel) system_name_unrest_rel

' Define system names for each sample
system_name_unrest_rel(1) = "Unrest_Relative_low_exp"
system_name_unrest_rel(2) = "Unrest_Relative_high_exp"
system_name_unrest_rel(3) = "Unrest_Relative_pooled"


'===========================================================
' BEGIN LOOP: Estimate Unrestricted Relative model for each sample
'===========================================================

for !s = 1 to !n_samples_unrest_rel

  '-----------------------------------------------------------
  ' 6.2.1: Set sample selection
  '-----------------------------------------------------------
  
  if !s = 1 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !s = 2 then
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      if !s = 3 then
        smpl @all if year=2017 or year=2021
      endif
    endif
  endif

  '-----------------------------------------------------------
  ' 6.2.2: Estimate individual LS equations
  '-----------------------------------------------------------
  ' Specification: w_i  x  (ln q_i - ln Q) = alpha_i + beta_i  x  logQ + SUM pi_ij  x  ln p_j + e_i
  ' This is the standard Rotterdam model form without restrictions
  '
  ' Coefficient numbering for EACH equation:
  '   c(1)        - Intercept (alpha_i)
  '   c(2)        - Income effect (beta_i)
  '   c(3)-c(13)  - Price effects (pi_i1 to pi_i11)
  
  ' Create vector of LHS variable names
  svector(11) lhs_rel_names
  lhs_rel_names(1) = "lhs_staples"
  lhs_rel_names(2) = "lhs_meat"
  lhs_rel_names(3) = "lhs_fish"
  lhs_rel_names(4) = "lhs_milk"
  lhs_rel_names(5) = "lhs_oils"
  lhs_rel_names(6) = "lhs_fruits"
  lhs_rel_names(7) = "lhs_vegetables"
  lhs_rel_names(8) = "lhs_other"
  lhs_rel_names(9) = "lhs_sweets"
  lhs_rel_names(10) = "lhs_beverages"
  lhs_rel_names(11) = "lhs_alcohol"
  
  ' Matrix to store coefficients: 11 commodities x 13 parameters
  matrix(11, 13) coef_rel
  
  ' Loop through each commodity and estimate individual LS equation
  for !i = 1 to 11
    %lhs = lhs_rel_names(!i)
    
    ' Estimate equation (no ridge regularization)
    equation eq_rel_{%lhs}.ls {%lhs} c logQ ln_staples_p ln_meat_p ln_fish_p ln_milk_p ln_oils_p ln_fruits_p ln_vegetables_p ln_other_p ln_sweets_p ln_beverages_p ln_alcohol_p
    
    ' Store coefficients
    coef_rel(!i, 1) = eq_rel_{%lhs}.@coefs(1)   ' Intercept
    coef_rel(!i, 2) = eq_rel_{%lhs}.@coefs(2)   ' Income
    for !j = 1 to 11
      coef_rel(!i, !j+2) = eq_rel_{%lhs}.@coefs(!j+2)  ' Prices
    next
  next

  '-----------------------------------------------------------
  ' 6.2.3: Bootstrap Standard Errors for Unrestricted Relative
  '-----------------------------------------------------------
  ' WILD RESIDUAL BOOTSTRAP for coefficient standard errors
  ' Uses common multiplier across equations to preserve correlation structure
  
  ' Manually calculate fitted values using stored coefficients
  ' Fitted = alpha + beta*logQ + sum(pi_ij * ln_p_j)
  series fit_rel_staples = coef_rel(1,1) + coef_rel(1,2)*logQ + coef_rel(1,3)*ln_staples_p + coef_rel(1,4)*ln_meat_p + coef_rel(1,5)*ln_fish_p + coef_rel(1,6)*ln_milk_p + coef_rel(1,7)*ln_oils_p + coef_rel(1,8)*ln_fruits_p + coef_rel(1,9)*ln_vegetables_p + coef_rel(1,10)*ln_other_p + coef_rel(1,11)*ln_sweets_p + coef_rel(1,12)*ln_beverages_p + coef_rel(1,13)*ln_alcohol_p
  
  series fit_rel_meat = coef_rel(2,1) + coef_rel(2,2)*logQ + coef_rel(2,3)*ln_staples_p + coef_rel(2,4)*ln_meat_p + coef_rel(2,5)*ln_fish_p + coef_rel(2,6)*ln_milk_p + coef_rel(2,7)*ln_oils_p + coef_rel(2,8)*ln_fruits_p + coef_rel(2,9)*ln_vegetables_p + coef_rel(2,10)*ln_other_p + coef_rel(2,11)*ln_sweets_p + coef_rel(2,12)*ln_beverages_p + coef_rel(2,13)*ln_alcohol_p
  
  series fit_rel_fish = coef_rel(3,1) + coef_rel(3,2)*logQ + coef_rel(3,3)*ln_staples_p + coef_rel(3,4)*ln_meat_p + coef_rel(3,5)*ln_fish_p + coef_rel(3,6)*ln_milk_p + coef_rel(3,7)*ln_oils_p + coef_rel(3,8)*ln_fruits_p + coef_rel(3,9)*ln_vegetables_p + coef_rel(3,10)*ln_other_p + coef_rel(3,11)*ln_sweets_p + coef_rel(3,12)*ln_beverages_p + coef_rel(3,13)*ln_alcohol_p
  
  series fit_rel_milk = coef_rel(4,1) + coef_rel(4,2)*logQ + coef_rel(4,3)*ln_staples_p + coef_rel(4,4)*ln_meat_p + coef_rel(4,5)*ln_fish_p + coef_rel(4,6)*ln_milk_p + coef_rel(4,7)*ln_oils_p + coef_rel(4,8)*ln_fruits_p + coef_rel(4,9)*ln_vegetables_p + coef_rel(4,10)*ln_other_p + coef_rel(4,11)*ln_sweets_p + coef_rel(4,12)*ln_beverages_p + coef_rel(4,13)*ln_alcohol_p
  
  series fit_rel_oils = coef_rel(5,1) + coef_rel(5,2)*logQ + coef_rel(5,3)*ln_staples_p + coef_rel(5,4)*ln_meat_p + coef_rel(5,5)*ln_fish_p + coef_rel(5,6)*ln_milk_p + coef_rel(5,7)*ln_oils_p + coef_rel(5,8)*ln_fruits_p + coef_rel(5,9)*ln_vegetables_p + coef_rel(5,10)*ln_other_p + coef_rel(5,11)*ln_sweets_p + coef_rel(5,12)*ln_beverages_p + coef_rel(5,13)*ln_alcohol_p
  
  series fit_rel_fruits = coef_rel(6,1) + coef_rel(6,2)*logQ + coef_rel(6,3)*ln_staples_p + coef_rel(6,4)*ln_meat_p + coef_rel(6,5)*ln_fish_p + coef_rel(6,6)*ln_milk_p + coef_rel(6,7)*ln_oils_p + coef_rel(6,8)*ln_fruits_p + coef_rel(6,9)*ln_vegetables_p + coef_rel(6,10)*ln_other_p + coef_rel(6,11)*ln_sweets_p + coef_rel(6,12)*ln_beverages_p + coef_rel(6,13)*ln_alcohol_p
  
  series fit_rel_vegetables = coef_rel(7,1) + coef_rel(7,2)*logQ + coef_rel(7,3)*ln_staples_p + coef_rel(7,4)*ln_meat_p + coef_rel(7,5)*ln_fish_p + coef_rel(7,6)*ln_milk_p + coef_rel(7,7)*ln_oils_p + coef_rel(7,8)*ln_fruits_p + coef_rel(7,9)*ln_vegetables_p + coef_rel(7,10)*ln_other_p + coef_rel(7,11)*ln_sweets_p + coef_rel(7,12)*ln_beverages_p + coef_rel(7,13)*ln_alcohol_p
  
  series fit_rel_other = coef_rel(8,1) + coef_rel(8,2)*logQ + coef_rel(8,3)*ln_staples_p + coef_rel(8,4)*ln_meat_p + coef_rel(8,5)*ln_fish_p + coef_rel(8,6)*ln_milk_p + coef_rel(8,7)*ln_oils_p + coef_rel(8,8)*ln_fruits_p + coef_rel(8,9)*ln_vegetables_p + coef_rel(8,10)*ln_other_p + coef_rel(8,11)*ln_sweets_p + coef_rel(8,12)*ln_beverages_p + coef_rel(8,13)*ln_alcohol_p
  
  series fit_rel_sweets = coef_rel(9,1) + coef_rel(9,2)*logQ + coef_rel(9,3)*ln_staples_p + coef_rel(9,4)*ln_meat_p + coef_rel(9,5)*ln_fish_p + coef_rel(9,6)*ln_milk_p + coef_rel(9,7)*ln_oils_p + coef_rel(9,8)*ln_fruits_p + coef_rel(9,9)*ln_vegetables_p + coef_rel(9,10)*ln_other_p + coef_rel(9,11)*ln_sweets_p + coef_rel(9,12)*ln_beverages_p + coef_rel(9,13)*ln_alcohol_p
  
  series fit_rel_beverages = coef_rel(10,1) + coef_rel(10,2)*logQ + coef_rel(10,3)*ln_staples_p + coef_rel(10,4)*ln_meat_p + coef_rel(10,5)*ln_fish_p + coef_rel(10,6)*ln_milk_p + coef_rel(10,7)*ln_oils_p + coef_rel(10,8)*ln_fruits_p + coef_rel(10,9)*ln_vegetables_p + coef_rel(10,10)*ln_other_p + coef_rel(10,11)*ln_sweets_p + coef_rel(10,12)*ln_beverages_p + coef_rel(10,13)*ln_alcohol_p
  
  series fit_rel_alcohol = coef_rel(11,1) + coef_rel(11,2)*logQ + coef_rel(11,3)*ln_staples_p + coef_rel(11,4)*ln_meat_p + coef_rel(11,5)*ln_fish_p + coef_rel(11,6)*ln_milk_p + coef_rel(11,7)*ln_oils_p + coef_rel(11,8)*ln_fruits_p + coef_rel(11,9)*ln_vegetables_p + coef_rel(11,10)*ln_other_p + coef_rel(11,11)*ln_sweets_p + coef_rel(11,12)*ln_beverages_p + coef_rel(11,13)*ln_alcohol_p
  
  ' Calculate residuals
  series res_rel_staples = lhs_staples - fit_rel_staples
  series res_rel_meat = lhs_meat - fit_rel_meat
  series res_rel_fish = lhs_fish - fit_rel_fish
  series res_rel_milk = lhs_milk - fit_rel_milk
  series res_rel_oils = lhs_oils - fit_rel_oils
  series res_rel_fruits = lhs_fruits - fit_rel_fruits
  series res_rel_vegetables = lhs_vegetables - fit_rel_vegetables
  series res_rel_other = lhs_other - fit_rel_other
  series res_rel_sweets = lhs_sweets - fit_rel_sweets
  series res_rel_beverages = lhs_beverages - fit_rel_beverages
  series res_rel_alcohol = lhs_alcohol - fit_rel_alcohol
  
  ' Backup original LHS variables
  series lhs_staples_orig_rel    = lhs_staples
  series lhs_meat_orig_rel       = lhs_meat
  series lhs_fish_orig_rel       = lhs_fish
  series lhs_milk_orig_rel       = lhs_milk
  series lhs_oils_orig_rel       = lhs_oils
  series lhs_fruits_orig_rel     = lhs_fruits
  series lhs_vegetables_orig_rel = lhs_vegetables
  series lhs_other_orig_rel      = lhs_other
  series lhs_sweets_orig_rel     = lhs_sweets
  series lhs_beverages_orig_rel  = lhs_beverages
  series lhs_alcohol_orig_rel    = lhs_alcohol
  
  ' Bootstrap loop
  !nboot = nboot_run
  matrix(11, 13) boot_se_rel  ' To store standard errors
  
  for !i = 1 to 11
    ' Create matrix to store bootstrap coefficients for this commodity
    matrix(!nboot, 13) boot_coefs_temp
    
    for !r = 1 to !nboot
      ' Generate wild multiplier (common across equations)
      series wild_rel = 2*(rnd>0.5) - 1
      
      ' Create bootstrap samples for all commodities
      series lhs_staples    = fit_rel_staples    + res_rel_staples*wild_rel
      series lhs_meat       = fit_rel_meat       + res_rel_meat*wild_rel
      series lhs_fish       = fit_rel_fish       + res_rel_fish*wild_rel
      series lhs_milk       = fit_rel_milk       + res_rel_milk*wild_rel
      series lhs_oils       = fit_rel_oils       + res_rel_oils*wild_rel
      series lhs_fruits     = fit_rel_fruits     + res_rel_fruits*wild_rel
      series lhs_vegetables = fit_rel_vegetables + res_rel_vegetables*wild_rel
      series lhs_other      = fit_rel_other      + res_rel_other*wild_rel
      series lhs_sweets     = fit_rel_sweets     + res_rel_sweets*wild_rel
      series lhs_beverages  = fit_rel_beverages  + res_rel_beverages*wild_rel
      series lhs_alcohol    = fit_rel_alcohol    + res_rel_alcohol*wild_rel
      
      ' Re-estimate this commodity's equation
      %lhs = lhs_rel_names(!i)
      equation eq_rel_boot_{%lhs}.ls {%lhs} c logQ ln_staples_p ln_meat_p ln_fish_p ln_milk_p ln_oils_p ln_fruits_p ln_vegetables_p ln_other_p ln_sweets_p ln_beverages_p ln_alcohol_p
      
      ' Store coefficients
      boot_coefs_temp(!r, 1) = eq_rel_boot_{%lhs}.@coefs(1)
      boot_coefs_temp(!r, 2) = eq_rel_boot_{%lhs}.@coefs(2)
      for !j = 1 to 11
        boot_coefs_temp(!r, !j+2) = eq_rel_boot_{%lhs}.@coefs(!j+2)
      next
    next
    
    ' Calculate bootstrap SEs for this commodity
    for !k = 1 to 13
      boot_se_rel(!i, !k) = @stdev(@columnextract(boot_coefs_temp, !k))
    next
  next
  
  ' Restore original LHS series
  series lhs_staples    = lhs_staples_orig_rel
  series lhs_meat       = lhs_meat_orig_rel
  series lhs_fish       = lhs_fish_orig_rel
  series lhs_milk       = lhs_milk_orig_rel
  series lhs_oils       = lhs_oils_orig_rel
  series lhs_fruits     = lhs_fruits_orig_rel
  series lhs_vegetables = lhs_vegetables_orig_rel
  series lhs_other      = lhs_other_orig_rel
  series lhs_sweets     = lhs_sweets_orig_rel
  series lhs_beverages  = lhs_beverages_orig_rel
  series lhs_alcohol    = lhs_alcohol_orig_rel
  
  '-----------------------------------------------------------
  ' 6.2.4: Create Results Table with Two Panels
  '-----------------------------------------------------------
  ' Table structure:
  '   Rows 1-3: Title and header info
  '   Row 4: Panel A header with column names
  '   Rows 5-15: Panel A coefficients (11 commodities)
  '   Row 16: Blank row
  '   Row 17: Panel B header with column names
  '   Rows 18-28: Panel B bootstrap SEs (11 commodities)
  
  %coef_suff = coef_suffix_homog(!s)
  %sample_label = sample_label_unrest(!s)
  
  table(28, 14) table_unrest_rel_{%coef_suff}
  
  ' Title and headers
  table_unrest_rel_{%coef_suff}(1, 1) = "Unrestricted Relative Quantity Model: " + %sample_label
  table_unrest_rel_{%coef_suff}(2, 1) = "Specification: w_i × (ln q_i - ln Q) = alpha_i + beta_i × ln(Q) + SUM pi_ij × ln(p_j) + e_i"
  
  ' Panel A: Coefficient Estimates
  table_unrest_rel_{%coef_suff}(4, 1) = "PANEL A: COEFFICIENT ESTIMATES"
  table_unrest_rel_{%coef_suff}(4, 2) = "Commodity"
  table_unrest_rel_{%coef_suff}(4, 3) = "Alpha"
  table_unrest_rel_{%coef_suff}(4, 4) = "Beta"
  table_unrest_rel_{%coef_suff}(4, 5) = "P_Staples"
  table_unrest_rel_{%coef_suff}(4, 6) = "P_Meat"
  table_unrest_rel_{%coef_suff}(4, 7) = "P_Fish"
  table_unrest_rel_{%coef_suff}(4, 8) = "P_Milk"
  table_unrest_rel_{%coef_suff}(4, 9) = "P_Oils"
  table_unrest_rel_{%coef_suff}(4, 10) = "P_Fruits"
  table_unrest_rel_{%coef_suff}(4, 11) = "P_Vegetables"
  table_unrest_rel_{%coef_suff}(4, 12) = "P_Other"
  table_unrest_rel_{%coef_suff}(4, 13) = "P_Sweets"
  table_unrest_rel_{%coef_suff}(4, 14) = "P_Beverages"
  
  ' Extend to 15 columns for alcohol price
  table_unrest_rel_{%coef_suff}.insertcol(last) 1
  table_unrest_rel_{%coef_suff}(4, 15) = "P_Alcohol"
  
  ' Fill Panel A with coefficients
  for !i = 1 to 11
    !row = !i + 4
    table_unrest_rel_{%coef_suff}(!row, 2) = food_names(!i)
    table_unrest_rel_{%coef_suff}(!row, 3) = @str(coef_rel(!i, 1), "f.4")
    table_unrest_rel_{%coef_suff}(!row, 4) = @str(coef_rel(!i, 2), "f.4")
    for !j = 1 to 11
      table_unrest_rel_{%coef_suff}(!row, !j+4) = @str(coef_rel(!i, !j+2), "f.4")
    next
  next
  
  ' Panel B: Bootstrap Standard Errors
  table_unrest_rel_{%coef_suff}(17, 1) = "PANEL B: BOOTSTRAP STANDARD ERRORS"
  table_unrest_rel_{%coef_suff}(17, 2) = "Commodity"
  table_unrest_rel_{%coef_suff}(17, 3) = "Alpha"
  table_unrest_rel_{%coef_suff}(17, 4) = "Beta"
  table_unrest_rel_{%coef_suff}(17, 5) = "P_Staples"
  table_unrest_rel_{%coef_suff}(17, 6) = "P_Meat"
  table_unrest_rel_{%coef_suff}(17, 7) = "P_Fish"
  table_unrest_rel_{%coef_suff}(17, 8) = "P_Milk"
  table_unrest_rel_{%coef_suff}(17, 9) = "P_Oils"
  table_unrest_rel_{%coef_suff}(17, 10) = "P_Fruits"
  table_unrest_rel_{%coef_suff}(17, 11) = "P_Vegetables"
  table_unrest_rel_{%coef_suff}(17, 12) = "P_Other"
  table_unrest_rel_{%coef_suff}(17, 13) = "P_Sweets"
  table_unrest_rel_{%coef_suff}(17, 14) = "P_Beverages"
  table_unrest_rel_{%coef_suff}(17, 15) = "P_Alcohol"
  
  ' Fill Panel B with bootstrap SEs
  for !i = 1 to 11
    !row = !i + 17
    table_unrest_rel_{%coef_suff}(!row, 2) = food_names(!i)
    table_unrest_rel_{%coef_suff}(!row, 3) = @str(boot_se_rel(!i, 1), "f.4")
    table_unrest_rel_{%coef_suff}(!row, 4) = @str(boot_se_rel(!i, 2), "f.4")
    for !j = 1 to 11
      table_unrest_rel_{%coef_suff}(!row, !j+4) = @str(boot_se_rel(!i, !j+2), "f.4")
    next
  next

next

' Restore pooled sample for subsequent analysis
smpl @all if year=2017 or year=2021


'===========================================================
' SECTION 7: RESTRICTED DEMAND SYSTEMS
'===========================================================

'----------------------------
' 7.1 Rotterdam GLS - Homogeneity Restricted - LOOP SETUP
'----------------------------
' HOMOGENEITY RESTRICTION: SUM_j pi_ij = 0 for all i
' This implements the theoretical requirement that demand is homogeneous of degree zero in prices
'
' Implementation: The coefficient on ln_alcohol_p in each equation is set to
' -(sum of coefficients on other prices), ensuring the sum across all prices equals zero
'
' Alcohol equation is omitted and recovered via adding-up constraints
' 10 equations estimated, alcohol (11th commodity) recovered afterward
'
' Coefficient numbering:
'   Intercepts: c(1) to c(10)      - alpha_1 to alpha_10
'   Income:     c(11) to c(20)     - beta_1 to beta_10
'   Prices:     c(101) to c(200)   - pi_ij for i=1..10, j=1..10
'   Pattern: Equation i has prices c(10*(i-1)+101) through c(10*(i-1)+110)
'
' Example for Staples (equation 1):
'   Own-price:   c(101) = pi_1,1 (staples-staples)
'   Cross-price: c(102) = pi_1,2 (staples-meat)
'   ...
'   Cross-price: c(110) = pi_1,10 (staples-beverages)
'   Alcohol:     -(c(101)+...+c(110)) = pi_1,11 (imposed by homogeneity)

' Estimate homogeneity-restricted model for multiple sample selections:
'   1. Low Expenditure (Q1 & Q2)
'   2. High Expenditure (Q3 & Q4)
'   3. Pooled (2017 & 2021)

!n_samples_homog = 3

' Create string vectors for system names and labels
svector(!n_samples_homog) system_name_homog
svector(!n_samples_homog) table_name_homog
svector(!n_samples_homog) sample_label_homog

' Define system names for each sample
system_name_homog(1) = "Rot_GLS_homog_low_exp"
system_name_homog(2) = "Rot_GLS_homog_high_exp"
system_name_homog(3) = "Rot_GLS_homog_pooled"

' Define table names for each sample
table_name_homog(1) = "table_homog_alcohol_coefs_low_exp"
table_name_homog(2) = "table_homog_alcohol_coefs_high_exp"
table_name_homog(3) = "table_homog_alcohol_coefs_pooled"

' Define coefficient suffix for each sample (for bootstrap SE naming)
svector(!n_samples_homog) coef_suffix_homog
coef_suffix_homog(1) = "low_exp"
coef_suffix_homog(2) = "high_exp"
coef_suffix_homog(3) = "pooled"

' Define labels for table titles
sample_label_homog(1) = "Low Expenditure (Q1 & Q2)"
sample_label_homog(2) = "High Expenditure (Q3 & Q4)"
sample_label_homog(3) = "Pooled (2017 & 2021)"


'===========================================================
' BEGIN LOOP: Estimate homogeneity model for each sample
'===========================================================

for !s = 1 to !n_samples_homog

  '-----------------------------------------------------------
  ' 7.1.1: Set sample selection
  '-----------------------------------------------------------
  
  if !s = 1 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !s = 2 then
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      if !s = 3 then
        smpl @all if year=2017 or year=2021
      endif
    endif
  endif

  '-----------------------------------------------------------
  ' 7.1.2: Create and estimate system
  '-----------------------------------------------------------
  %sys_name = system_name_homog(!s)
  system {%sys_name}

  {%sys_name}.append lhs_staples = c(1) + c(11)*logQ + c(101)*ln_staples_p + c(102)*ln_meat_p + c(103)*ln_fish_p + c(104)*ln_milk_p + c(105)*ln_oils_p + c(106)*ln_fruits_p + c(107)*ln_vegetables_p + c(108)*ln_other_p + c(109)*ln_sweets_p + c(110)*ln_beverages_p - (c(101)+c(102)+c(103)+c(104)+c(105)+c(106)+c(107)+c(108)+c(109)+c(110))*ln_alcohol_p

  {%sys_name}.append lhs_meat = c(2) + c(12)*logQ + c(111)*ln_staples_p + c(112)*ln_meat_p + c(113)*ln_fish_p + c(114)*ln_milk_p + c(115)*ln_oils_p + c(116)*ln_fruits_p + c(117)*ln_vegetables_p + c(118)*ln_other_p + c(119)*ln_sweets_p + c(120)*ln_beverages_p - (c(111)+c(112)+c(113)+c(114)+c(115)+c(116)+c(117)+c(118)+c(119)+c(120))*ln_alcohol_p

  {%sys_name}.append lhs_fish = c(3) + c(13)*logQ + c(121)*ln_staples_p + c(122)*ln_meat_p + c(123)*ln_fish_p + c(124)*ln_milk_p + c(125)*ln_oils_p + c(126)*ln_fruits_p + c(127)*ln_vegetables_p + c(128)*ln_other_p + c(129)*ln_sweets_p + c(130)*ln_beverages_p - (c(121)+c(122)+c(123)+c(124)+c(125)+c(126)+c(127)+c(128)+c(129)+c(130))*ln_alcohol_p

  {%sys_name}.append lhs_milk = c(4) + c(14)*logQ + c(131)*ln_staples_p + c(132)*ln_meat_p + c(133)*ln_fish_p + c(134)*ln_milk_p + c(135)*ln_oils_p + c(136)*ln_fruits_p + c(137)*ln_vegetables_p + c(138)*ln_other_p + c(139)*ln_sweets_p + c(140)*ln_beverages_p - (c(131)+c(132)+c(133)+c(134)+c(135)+c(136)+c(137)+c(138)+c(139)+c(140))*ln_alcohol_p

  {%sys_name}.append lhs_oils = c(5) + c(15)*logQ + c(141)*ln_staples_p + c(142)*ln_meat_p + c(143)*ln_fish_p + c(144)*ln_milk_p + c(145)*ln_oils_p + c(146)*ln_fruits_p + c(147)*ln_vegetables_p + c(148)*ln_other_p + c(149)*ln_sweets_p + c(150)*ln_beverages_p - (c(141)+c(142)+c(143)+c(144)+c(145)+c(146)+c(147)+c(148)+c(149)+c(150))*ln_alcohol_p

  {%sys_name}.append lhs_fruits = c(6) + c(16)*logQ + c(151)*ln_staples_p + c(152)*ln_meat_p + c(153)*ln_fish_p + c(154)*ln_milk_p + c(155)*ln_oils_p + c(156)*ln_fruits_p + c(157)*ln_vegetables_p + c(158)*ln_other_p + c(159)*ln_sweets_p + c(160)*ln_beverages_p - (c(151)+c(152)+c(153)+c(154)+c(155)+c(156)+c(157)+c(158)+c(159)+c(160))*ln_alcohol_p

  {%sys_name}.append lhs_vegetables = c(7) + c(17)*logQ + c(161)*ln_staples_p + c(162)*ln_meat_p + c(163)*ln_fish_p + c(164)*ln_milk_p + c(165)*ln_oils_p + c(166)*ln_fruits_p + c(167)*ln_vegetables_p + c(168)*ln_other_p + c(169)*ln_sweets_p + c(170)*ln_beverages_p - (c(161)+c(162)+c(163)+c(164)+c(165)+c(166)+c(167)+c(168)+c(169)+c(170))*ln_alcohol_p

  {%sys_name}.append lhs_other = c(8) + c(18)*logQ + c(171)*ln_staples_p + c(172)*ln_meat_p + c(173)*ln_fish_p + c(174)*ln_milk_p + c(175)*ln_oils_p + c(176)*ln_fruits_p + c(177)*ln_vegetables_p + c(178)*ln_other_p + c(179)*ln_sweets_p + c(180)*ln_beverages_p - (c(171)+c(172)+c(173)+c(174)+c(175)+c(176)+c(177)+c(178)+c(179)+c(180))*ln_alcohol_p

  {%sys_name}.append lhs_sweets = c(9) + c(19)*logQ + c(181)*ln_staples_p + c(182)*ln_meat_p + c(183)*ln_fish_p + c(184)*ln_milk_p + c(185)*ln_oils_p + c(186)*ln_fruits_p + c(187)*ln_vegetables_p + c(188)*ln_other_p + c(189)*ln_sweets_p + c(190)*ln_beverages_p - (c(181)+c(182)+c(183)+c(184)+c(185)+c(186)+c(187)+c(188)+c(189)+c(190))*ln_alcohol_p

  {%sys_name}.append lhs_beverages = c(10) + c(20)*logQ + c(191)*ln_staples_p + c(192)*ln_meat_p + c(193)*ln_fish_p + c(194)*ln_milk_p + c(195)*ln_oils_p + c(196)*ln_fruits_p + c(197)*ln_vegetables_p + c(198)*ln_other_p + c(199)*ln_sweets_p + c(200)*ln_beverages_p - (c(191)+c(192)+c(193)+c(194)+c(195)+c(196)+c(197)+c(198)+c(199)+c(200))*ln_alcohol_p

  {%sys_name}.sur


  '-----------------------------------------------------------
  ' 7.1.3: Bootstrap for Homogeneity Model
  '-----------------------------------------------------------
' WILD RESIDUAL BOOTSTRAP with COMMON MULTIPLIER
' Purpose: Obtain standard errors for all coefficients including recovered alcohol (11th commodity)
'
' Methodology:
'   1. Estimate baseline model and extract residuals
'   2. Generate Rademacher multipliers: v_t ~ {-1, +1} with equal probability
'   3. Create bootstrap samples: LHS* = fitted + v_t  x  residual
'   4. Re-estimate model on bootstrap sample
'   5. Recover 11th commodity coefficients via adding-up constraints
'   6. Repeat for nboot iterations
'   7. Compute bootstrap standard errors, t-statistics, and p-values
'
' Why common multiplier across equations:
'   Preserves contemporaneous correlation structure across equations
'
' Coefficient recovery for Alcohol (11th commodity):
'   Intercept (alpha_11):  -(SUMalpha_i) for i=1..10
'   Income (beta_11):     -(SUMbeta_i) for i=1..10
'   Prices (pi_11,j):   -(SUMpi_i,j) for i=1..10 and each j
'   Own-price (pi_11,11): -(SUMpi_11,j) for j=1..10 (homogeneity)

' 1. Baseline estimation already done above

  '-----------------------------------------------------------
  ' 2. Store Baseline Coefficients (Including Recovered 11th Commodity)
  '-----------------------------------------------------------

  !ncoef_est = {%sys_name}.@ncoefs  ' Number of estimated coefficients (200)
  !ncoef_total = !ncoef_est + 23           ' Add 11th commodity: 1 intercept + 1 income + 11 price coefficients + 10 cross-price (pi_i,11)

  vector(!ncoef_total) b0

  ' Store estimated coefficients (intercepts, income, price coefficients for 10 goods)
  for !i = 1 to !ncoef_est
    b0(!i) = {%sys_name}.@coefs(!i)
  next

' Recover and store 11th commodity (Alcohol) coefficients via adding-up constraints

' Position !ncoef_est+1: Intercept for Alcohol (alpha_11)
' Adding-up: SUMalpha_i = 0, so alpha_11 = -(alpha_1 + alpha_2 + ... + alpha_10)
b0(!ncoef_est+1) = -(c(1) + c(2) + c(3) + c(4) + c(5) + c(6) + c(7) + c(8) + c(9) + c(10))

' Position !ncoef_est+2: Income coefficient for Alcohol (beta_11)
' Adding-up: SUMbeta_i = 0, so beta_11 = -(beta_1 + beta_2 + ... + beta_10)
b0(!ncoef_est+2) = -(c(11) + c(12) + c(13) + c(14) + c(15) + c(16) + c(17) + c(18) + c(19) + c(20))

' Positions !ncoef_est+3 to !ncoef_est+12: Price coefficients for Alcohol (pi_11,j for j=1..10)
' For each price j, homogeneity requires SUM_i pi_i,j = 0
' So pi_11,j = -(pi_1,j + pi_2,j + ... + pi_10,j)
' These represent alcohol's cross-price effects with each of the 10 other goods

' pi_11,1 (Alcohol-Staples cross-price)
b0(!ncoef_est+3) = -(c(101) + c(111) + c(121) + c(131) + c(141) + c(151) + c(161) + c(171) + c(181) + c(191))

' pi_11,2 (Alcohol-Meat cross-price)
b0(!ncoef_est+4) = -(c(102) + c(112) + c(122) + c(132) + c(142) + c(152) + c(162) + c(172) + c(182) + c(192))

' pi_11,3 (Alcohol-Fish cross-price)
b0(!ncoef_est+5) = -(c(103) + c(113) + c(123) + c(133) + c(143) + c(153) + c(163) + c(173) + c(183) + c(193))

' pi_11,4 (Alcohol-Milk cross-price)
b0(!ncoef_est+6) = -(c(104) + c(114) + c(124) + c(134) + c(144) + c(154) + c(164) + c(174) + c(184) + c(194))

' pi_11,5 (Alcohol-Oils cross-price)
b0(!ncoef_est+7) = -(c(105) + c(115) + c(125) + c(135) + c(145) + c(155) + c(165) + c(175) + c(185) + c(195))

' pi_11,6 (Alcohol-Fruits cross-price)
b0(!ncoef_est+8) = -(c(106) + c(116) + c(126) + c(136) + c(146) + c(156) + c(166) + c(176) + c(186) + c(196))

' pi_11,7 (Alcohol-Vegetables cross-price)
b0(!ncoef_est+9) = -(c(107) + c(117) + c(127) + c(137) + c(147) + c(157) + c(167) + c(177) + c(187) + c(197))

' pi_11,8 (Alcohol-Other cross-price)
b0(!ncoef_est+10) = -(c(108) + c(118) + c(128) + c(138) + c(148) + c(158) + c(168) + c(178) + c(188) + c(198))

' pi_11,9 (Alcohol-Sweets cross-price)
b0(!ncoef_est+11) = -(c(109) + c(119) + c(129) + c(139) + c(149) + c(159) + c(169) + c(179) + c(189) + c(199))

' pi_11,10 (Alcohol-Beverages cross-price)
b0(!ncoef_est+12) = -(c(110) + c(120) + c(130) + c(140) + c(150) + c(160) + c(170) + c(180) + c(190) + c(200))

' Position !ncoef_est+13: pi_11,11 (Alcohol own-price coefficient)
' From homogeneity constraint for alcohol equation: SUMpi_11,j = 0
' So pi_11,11 = -(pi_11,1 + pi_11,2 + ... + pi_11,10)
  b0(!ncoef_est+13) = -(b0(!ncoef_est+3) + b0(!ncoef_est+4) + b0(!ncoef_est+5) + b0(!ncoef_est+6) + b0(!ncoef_est+7) + b0(!ncoef_est+8) + b0(!ncoef_est+9) + b0(!ncoef_est+10) + b0(!ncoef_est+11) + b0(!ncoef_est+12))

' Positions !ncoef_est+14 to !ncoef_est+23: Cross-price coefficients (pi_i,11 for i=1..10)
' These represent how each food commodity's demand responds to alcohol price
' From homogeneity constraint for each equation i: SUM_j pi_i,j = 0
' So pi_i,11 = -(pi_i,1 + pi_i,2 + ... + pi_i,10)

' pi_1,11 (Staples response to Alcohol price)
b0(!ncoef_est+14) = -(c(101) + c(102) + c(103) + c(104) + c(105) + c(106) + c(107) + c(108) + c(109) + c(110))

' pi_2,11 (Meat response to Alcohol price)
b0(!ncoef_est+15) = -(c(111) + c(112) + c(113) + c(114) + c(115) + c(116) + c(117) + c(118) + c(119) + c(120))

' pi_3,11 (Fish response to Alcohol price)
b0(!ncoef_est+16) = -(c(121) + c(122) + c(123) + c(124) + c(125) + c(126) + c(127) + c(128) + c(129) + c(130))

' pi_4,11 (Milk response to Alcohol price)
b0(!ncoef_est+17) = -(c(131) + c(132) + c(133) + c(134) + c(135) + c(136) + c(137) + c(138) + c(139) + c(140))

' pi_5,11 (Oils response to Alcohol price)
b0(!ncoef_est+18) = -(c(141) + c(142) + c(143) + c(144) + c(145) + c(146) + c(147) + c(148) + c(149) + c(150))

' pi_6,11 (Fruits response to Alcohol price)
b0(!ncoef_est+19) = -(c(151) + c(152) + c(153) + c(154) + c(155) + c(156) + c(157) + c(158) + c(159) + c(160))

' pi_7,11 (Vegetables response to Alcohol price)
b0(!ncoef_est+20) = -(c(161) + c(162) + c(163) + c(164) + c(165) + c(166) + c(167) + c(168) + c(169) + c(170))

' pi_8,11 (Other response to Alcohol price)
b0(!ncoef_est+21) = -(c(171) + c(172) + c(173) + c(174) + c(175) + c(176) + c(177) + c(178) + c(179) + c(180))

' pi_9,11 (Sweets response to Alcohol price)
b0(!ncoef_est+22) = -(c(181) + c(182) + c(183) + c(184) + c(185) + c(186) + c(187) + c(188) + c(189) + c(190))

' pi_10,11 (Beverages response to Alcohol price)
b0(!ncoef_est+23) = -(c(191) + c(192) + c(193) + c(194) + c(195) + c(196) + c(197) + c(198) + c(199) + c(200))


  '-----------------------------------------------------------
  ' 3. Make Residuals and Fitted Values for Each Equation
  '-----------------------------------------------------------
  {%sys_name}.makeresids res_staples res_meat res_fish res_milk res_oils res_fruits res_vegetables res_other res_sweets res_beverages

  series fit_staples    = lhs_staples    - res_staples
series fit_meat       = lhs_meat       - res_meat
series fit_fish       = lhs_fish       - res_fish
series fit_milk       = lhs_milk       - res_milk
series fit_oils       = lhs_oils       - res_oils
series fit_fruits     = lhs_fruits     - res_fruits
series fit_vegetables = lhs_vegetables - res_vegetables
series fit_other      = lhs_other      - res_other
series fit_sweets     = lhs_sweets     - res_sweets
series fit_beverages  = lhs_beverages  - res_beverages

' Backup original LHS variables to restore after bootstrap
  series lhs_staples_orig    = lhs_staples
  series lhs_meat_orig       = lhs_meat
  series lhs_fish_orig       = lhs_fish
  series lhs_milk_orig       = lhs_milk
  series lhs_oils_orig       = lhs_oils
  series lhs_fruits_orig     = lhs_fruits
  series lhs_vegetables_orig = lhs_vegetables
  series lhs_other_orig      = lhs_other
  series lhs_sweets_orig     = lhs_sweets
  series lhs_beverages_orig  = lhs_beverages


  '-----------------------------------------------------------
  ' 4. Bootstrap Loop
  '-----------------------------------------------------------
  ' IMPORTANT: Set nboot to desired number of bootstrap replications
  ' Recommended values:
  !nboot = nboot_run
  matrix(!nboot, !ncoef_total) boot_coefs

  for !r = 1 to !nboot

    ' Generate wild-bootstrap multiplier: v_t ~ Rademacher(1) = {-1, +1} with P=0.5
    ' This is the same multiplier used across all equations (common multiplier)
    series wild = 2*(rnd>0.5) - 1

    ' Construct bootstrap LHS for each equation: LHS* = fitted + v_t  x  residual
    series lhs_staples    = fit_staples    + res_staples*wild
    series lhs_meat       = fit_meat       + res_meat*wild
    series lhs_fish       = fit_fish       + res_fish*wild
    series lhs_milk       = fit_milk       + res_milk*wild
    series lhs_oils       = fit_oils       + res_oils*wild
    series lhs_fruits     = fit_fruits     + res_fruits*wild
    series lhs_vegetables = fit_vegetables + res_vegetables*wild
    series lhs_other      = fit_other      + res_other*wild
    series lhs_sweets     = fit_sweets     + res_sweets*wild
    series lhs_beverages  = fit_beverages  + res_beverages*wild

    ' Re-estimate system on bootstrap sample
    {%sys_name}.sur

    ' Store estimated coefficients for this bootstrap iteration
    for !k = 1 to !ncoef_est
      boot_coefs(!r, !k) = {%sys_name}.@coefs(!k)
    next

    ' Recover and store 11th commodity coefficients for this bootstrap iteration
    ' Use the same formulas as baseline recovery
    
    ' Intercept for Alcohol (alpha_11)
    boot_coefs(!r, !ncoef_est+1) = -(c(1) + c(2) + c(3) + c(4) + c(5) + c(6) + c(7) + c(8) + c(9) + c(10))

    ' Income coefficient for Alcohol (beta_11)
    boot_coefs(!r, !ncoef_est+2) = -(c(11) + c(12) + c(13) + c(14) + c(15) + c(16) + c(17) + c(18) + c(19) + c(20))

    ' Price coefficients for Alcohol (pi_11,1 to pi_11,10)
    boot_coefs(!r, !ncoef_est+3) = -(c(101) + c(111) + c(121) + c(131) + c(141) + c(151) + c(161) + c(171) + c(181) + c(191))
    boot_coefs(!r, !ncoef_est+4) = -(c(102) + c(112) + c(122) + c(132) + c(142) + c(152) + c(162) + c(172) + c(182) + c(192))
    boot_coefs(!r, !ncoef_est+5) = -(c(103) + c(113) + c(123) + c(133) + c(143) + c(153) + c(163) + c(173) + c(183) + c(193))
    boot_coefs(!r, !ncoef_est+6) = -(c(104) + c(114) + c(124) + c(134) + c(144) + c(154) + c(164) + c(174) + c(184) + c(194))
    boot_coefs(!r, !ncoef_est+7) = -(c(105) + c(115) + c(125) + c(135) + c(145) + c(155) + c(165) + c(175) + c(185) + c(195))
    boot_coefs(!r, !ncoef_est+8) = -(c(106) + c(116) + c(126) + c(136) + c(146) + c(156) + c(166) + c(176) + c(186) + c(196))
    boot_coefs(!r, !ncoef_est+9) = -(c(107) + c(117) + c(127) + c(137) + c(147) + c(157) + c(167) + c(177) + c(187) + c(197))
    boot_coefs(!r, !ncoef_est+10) = -(c(108) + c(118) + c(128) + c(138) + c(148) + c(158) + c(168) + c(178) + c(188) + c(198))
    boot_coefs(!r, !ncoef_est+11) = -(c(109) + c(119) + c(129) + c(139) + c(149) + c(159) + c(169) + c(179) + c(189) + c(199))
    boot_coefs(!r, !ncoef_est+12) = -(c(110) + c(120) + c(130) + c(140) + c(150) + c(160) + c(170) + c(180) + c(190) + c(200))

    ' Alcohol own-price (pi_11,11) from homogeneity constraint
    boot_coefs(!r, !ncoef_est+13) = -(boot_coefs(!r, !ncoef_est+3) + boot_coefs(!r, !ncoef_est+4) + boot_coefs(!r, !ncoef_est+5) + boot_coefs(!r, !ncoef_est+6) + boot_coefs(!r, !ncoef_est+7) + boot_coefs(!r, !ncoef_est+8) + boot_coefs(!r, !ncoef_est+9) + boot_coefs(!r, !ncoef_est+10) + boot_coefs(!r, !ncoef_est+11) + boot_coefs(!r, !ncoef_est+12))

    ' Cross-price coefficients (pi_i,11 for i=1..10) - food commodities' response to alcohol price
    boot_coefs(!r, !ncoef_est+14) = -(c(101) + c(102) + c(103) + c(104) + c(105) + c(106) + c(107) + c(108) + c(109) + c(110))
    boot_coefs(!r, !ncoef_est+15) = -(c(111) + c(112) + c(113) + c(114) + c(115) + c(116) + c(117) + c(118) + c(119) + c(120))
    boot_coefs(!r, !ncoef_est+16) = -(c(121) + c(122) + c(123) + c(124) + c(125) + c(126) + c(127) + c(128) + c(129) + c(130))
    boot_coefs(!r, !ncoef_est+17) = -(c(131) + c(132) + c(133) + c(134) + c(135) + c(136) + c(137) + c(138) + c(139) + c(140))
    boot_coefs(!r, !ncoef_est+18) = -(c(141) + c(142) + c(143) + c(144) + c(145) + c(146) + c(147) + c(148) + c(149) + c(150))
    boot_coefs(!r, !ncoef_est+19) = -(c(151) + c(152) + c(153) + c(154) + c(155) + c(156) + c(157) + c(158) + c(159) + c(160))
    boot_coefs(!r, !ncoef_est+20) = -(c(161) + c(162) + c(163) + c(164) + c(165) + c(166) + c(167) + c(168) + c(169) + c(170))
    boot_coefs(!r, !ncoef_est+21) = -(c(171) + c(172) + c(173) + c(174) + c(175) + c(176) + c(177) + c(178) + c(179) + c(180))
    boot_coefs(!r, !ncoef_est+22) = -(c(181) + c(182) + c(183) + c(184) + c(185) + c(186) + c(187) + c(188) + c(189) + c(190))
    boot_coefs(!r, !ncoef_est+23) = -(c(191) + c(192) + c(193) + c(194) + c(195) + c(196) + c(197) + c(198) + c(199) + c(200))

  next


  '-----------------------------------------------------------
  ' 5. Compute Bootstrap Means and Standard Errors
  '-----------------------------------------------------------
  ' Calculate column means (average across bootstrap iterations)
  vector(!ncoef_total) boot_mean = @cmean(boot_coefs)

  ' Calculate column standard deviations (bootstrap standard errors)
  vector(!ncoef_total) boot_se = @cstdev(boot_coefs)

  ' Store results in coefficient vectors for easy access
  ' Use dynamic naming based on sample selection
  %coef_suff = coef_suffix_homog(!s)
  coef(!ncoef_total) boot_mean_coef_homog_{%coef_suff}
  coef(!ncoef_total) boot_se_coef_homog_{%coef_suff}
  boot_mean_coef_homog_{%coef_suff} = boot_mean
  boot_se_coef_homog_{%coef_suff} = boot_se


  '-----------------------------------------------------------
  ' 6. Calculate T-Statistics and P-Values for All Coefficients
  '-----------------------------------------------------------
  ' Degrees of freedom for t-distribution
  scalar df_rot = {%sys_name}.@regobs - !ncoef_est

  vector(!ncoef_total) boot_tstat
  vector(!ncoef_total) boot_pval

  ' For each coefficient, calculate t-stat = coefficient / SE
  ' And corresponding two-tailed p-value
  for !k = 1 to !ncoef_total
    boot_tstat(!k) = b0(!k) / boot_se(!k)
    boot_pval(!k) = 2*(1 - @ctdist(@abs(boot_tstat(!k)), df_rot))
  next

  coef(!ncoef_total) boot_tstat_coef_homog_{%coef_suff}
  coef(!ncoef_total) boot_pval_coef_homog_{%coef_suff}
  boot_tstat_coef_homog_{%coef_suff} = boot_tstat
  boot_pval_coef_homog_{%coef_suff} = boot_pval


  '-----------------------------------------------------------
  ' 7. Create Comprehensive Table for Alcohol (11th Commodity) Coefficients
  '-----------------------------------------------------------
  %tbl_name = table_name_homog(!s)
  table {%tbl_name}
  {%tbl_name}(1,1) = "Alcohol (11th commodity) - All Coefficients RECOVERED"
  {%tbl_name}(1,2) = sample_label_homog(!s)
  {%tbl_name}(2,1) = "Parameter"
  {%tbl_name}(2,2) = "Coefficient"
  {%tbl_name}(2,3) = "Boot SE"
  {%tbl_name}(2,4) = "t-Statistic"
  {%tbl_name}(2,5) = "Prob"

  !row = 3

  ' Intercept
  {%tbl_name}(!row, 1) = "Intercept (alpha_11)"
  {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+1))
  {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+1))
  {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+1))
  {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+1))
  !row = !row + 1

  ' Income coefficient
  {%tbl_name}(!row, 1) = "Income (beta_11)"
  {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+2))
  {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+2))
  {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+2))
  {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+2))
  !row = !row + 1

  ' Blank row
  !row = !row + 1

  ' Price coefficients header
  {%tbl_name}(!row, 1) = "Price Coefficients:"
  !row = !row + 1

  ' Price coefficient names
  svector(11) price_names
  price_names(1) = "Staples"
  price_names(2) = "Meat"
  price_names(3) = "Fish"
  price_names(4) = "Milk"
  price_names(5) = "Oils"
  price_names(6) = "Fruits"
  price_names(7) = "Vegetables"
  price_names(8) = "Other"
  price_names(9) = "Sweets"
  price_names(10) = "Beverages"
  price_names(11) = "Alcohol (own)"

  ' Price coefficients pi_11,1 to pi_11,11 (Alcohol equation coefficients)
  for !i = 1 to 11
    {%tbl_name}(!row, 1) = "pi_11," + @str(!i) + " (" + price_names(!i) + ")"
    {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+2+!i))
    {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+2+!i))
    {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+2+!i))
    {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+2+!i))
    !row = !row + 1
  next

  ' Blank row
  !row = !row + 1

  ' Food commodities' response to Alcohol price header
  {%tbl_name}(!row, 1) = "Food Commodities' Response to Alcohol Price:"
  !row = !row + 1

  ' Commodity names for pi_i,11
  svector(10) commodity_names
  commodity_names(1) = "Staples"
  commodity_names(2) = "Meat"
  commodity_names(3) = "Fish"
  commodity_names(4) = "Milk"
  commodity_names(5) = "Oils"
  commodity_names(6) = "Fruits"
  commodity_names(7) = "Vegetables"
  commodity_names(8) = "Other"
  commodity_names(9) = "Sweets"
  commodity_names(10) = "Beverages"

  ' Price coefficients pi_1,11 to pi_10,11 (Food commodities' response to Alcohol price)
  for !i = 1 to 10
    {%tbl_name}(!row, 1) = "pi_" + @str(!i) + ",11 (" + commodity_names(!i) + " to Alcohol)"
    {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+13+!i))
    {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+13+!i))
    {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+13+!i))
    {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+13+!i))
    !row = !row + 1
  next

  'show {%tbl_name}


  '-----------------------------------------------------------
  ' 8. Restore Baseline Setup
  '-----------------------------------------------------------
  ' Restore original LHS series (before bootstrap modification)
  series lhs_staples    = lhs_staples_orig
  series lhs_meat       = lhs_meat_orig
  series lhs_fish       = lhs_fish_orig
  series lhs_milk       = lhs_milk_orig
  series lhs_oils       = lhs_oils_orig
  series lhs_fruits     = lhs_fruits_orig
  series lhs_vegetables = lhs_vegetables_orig
  series lhs_other      = lhs_other_orig
  series lhs_sweets     = lhs_sweets_orig
  series lhs_beverages  = lhs_beverages_orig

  ' Re-run baseline estimation to reset coefficients
  {%sys_name}.sur

  ' Display summary message (commented out)
  '@uiprompt("Bootstrap complete! Check table: " + %tbl_name)

next

' Restore pooled sample for subsequent analysis
smpl @all if year=2017 or year=2021


'----------------------------
' 7.2 Rotterdam GLS - Symmetry and Homogeneity Restricted
'----------------------------
' SYMMETRY RESTRICTION: pi_ij = pi_ji for all i,j
' This imposes Slutsky symmetry from utility maximization theory
'
' Combined with homogeneity restriction: SUM_j pi_ij = 0 for all i
'
' Implementation: Price coefficients are constrained to be symmetric
' Coefficient c(102) appears in both equation 1 (staples) for ln_meat_p
'   AND in equation 2 (meat) for ln_staples_p, ensuring pi_1,2 = pi_2,1
'
' Alcohol equation is omitted and recovered via adding-up constraints
'
' Coefficient numbering (symmetric):
'   Intercepts: c(1) to c(10)      - alpha_1 to alpha_10
'   Income:     c(11) to c(20)     - beta_1 to beta_10
'   Prices:     c(101) to c(155)   - Unique pi_ij (symmetric matrix, 55 unique values)
'
' Symmetric price matrix structure:
'   Diagonal: c(101), c(111), c(120), c(128), c(135), c(141), c(146), c(150), c(153), c(155)
'   Off-diagonal: Shared coefficients (e.g., c(102) for staples-meat interaction)

'===========================================================
' LOOP SETUP: Estimate symmetry model for each sample
'===========================================================

!n_samples_symmetry = 3
svector(!n_samples_symmetry) system_name_symmetry
svector(!n_samples_symmetry) table_name_symmetry
svector(!n_samples_symmetry) sample_label_symmetry

' Define system names for each sample
system_name_symmetry(1) = "Rot_GLS_symmetry_homog_low_exp"
system_name_symmetry(2) = "Rot_GLS_symmetry_homog_high_exp"
system_name_symmetry(3) = "Rot_GLS_symmetry_homog_pooled"

' Define table names for each sample
table_name_symmetry(1) = "table_symmetry_alcohol_coefs_low_exp"
table_name_symmetry(2) = "table_symmetry_alcohol_coefs_high_exp"
table_name_symmetry(3) = "table_symmetry_alcohol_coefs_pooled"

' Define coefficient suffix for each sample (for bootstrap SE naming)
svector(!n_samples_symmetry) coef_suffix_symmetry
coef_suffix_symmetry(1) = "low_exp"
coef_suffix_symmetry(2) = "high_exp"
coef_suffix_symmetry(3) = "pooled"

' Define labels for table titles
sample_label_symmetry(1) = "Low Expenditure (Q1 & Q2)"
sample_label_symmetry(2) = "High Expenditure (Q3 & Q4)"
sample_label_symmetry(3) = "Pooled (2017 & 2021)"


'===========================================================
' BEGIN LOOP: Estimate symmetry model for each sample
'===========================================================

for !s = 1 to !n_samples_symmetry

  '-----------------------------------------------------------
  ' 7.2.1: Set sample selection
  '-----------------------------------------------------------
  
  if !s = 1 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !s = 2 then
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      if !s = 3 then
        smpl @all if year=2017 or year=2021
      endif
    endif
  endif

  '-----------------------------------------------------------
  ' 7.2.2: Create and estimate system
  '-----------------------------------------------------------
  %sys_name = system_name_symmetry(!s)
  system {%sys_name}

  '-----------------------------------------------------------
  ' 7.2.2 (continued): System equations
  '-----------------------------------------------------------
  %sys_name = system_name_symmetry(!s)
  system {%sys_name}

  {%sys_name}.append lhs_staples    = c(1)  + c(11)*logQ + c(101)*ln_staples_p    + c(102)*ln_meat_p       + c(103)*ln_fish_p       + c(104)*ln_milk_p       + c(105)*ln_oils_p       + c(106)*ln_fruits_p     + c(107)*ln_vegetables_p + c(108)*ln_other_p      + c(109)*ln_sweets_p     + c(110)*ln_beverages_p  - (c(101)+c(102)+c(103)+c(104)+c(105)+c(106)+c(107)+c(108)+c(109)+c(110))*ln_alcohol_p

  {%sys_name}.append lhs_meat       = c(2)  + c(12)*logQ + c(102)*ln_staples_p    + c(111)*ln_meat_p       + c(112)*ln_fish_p       + c(113)*ln_milk_p       + c(114)*ln_oils_p       + c(115)*ln_fruits_p     + c(116)*ln_vegetables_p + c(117)*ln_other_p      + c(118)*ln_sweets_p     + c(119)*ln_beverages_p  - (c(102)+c(111)+c(112)+c(113)+c(114)+c(115)+c(116)+c(117)+c(118)+c(119))*ln_alcohol_p

  {%sys_name}.append lhs_fish       = c(3)  + c(13)*logQ + c(103)*ln_staples_p    + c(112)*ln_meat_p       + c(120)*ln_fish_p       + c(121)*ln_milk_p       + c(122)*ln_oils_p       + c(123)*ln_fruits_p     + c(124)*ln_vegetables_p + c(125)*ln_other_p      + c(126)*ln_sweets_p     + c(127)*ln_beverages_p  - (c(103)+c(112)+c(120)+c(121)+c(122)+c(123)+c(124)+c(125)+c(126)+c(127))*ln_alcohol_p

  {%sys_name}.append lhs_milk       = c(4)  + c(14)*logQ + c(104)*ln_staples_p    + c(113)*ln_meat_p       + c(121)*ln_fish_p       + c(128)*ln_milk_p       + c(129)*ln_oils_p       + c(130)*ln_fruits_p     + c(131)*ln_vegetables_p + c(132)*ln_other_p      + c(133)*ln_sweets_p     + c(134)*ln_beverages_p  - (c(104)+c(113)+c(121)+c(128)+c(129)+c(130)+c(131)+c(132)+c(133)+c(134))*ln_alcohol_p

  {%sys_name}.append lhs_oils       = c(5)  + c(15)*logQ + c(105)*ln_staples_p    + c(114)*ln_meat_p       + c(122)*ln_fish_p       + c(129)*ln_milk_p       + c(135)*ln_oils_p       + c(136)*ln_fruits_p     + c(137)*ln_vegetables_p + c(138)*ln_other_p      + c(139)*ln_sweets_p     + c(140)*ln_beverages_p  - (c(105)+c(114)+c(122)+c(129)+c(135)+c(136)+c(137)+c(138)+c(139)+c(140))*ln_alcohol_p

  {%sys_name}.append lhs_fruits     = c(6)  + c(16)*logQ + c(106)*ln_staples_p    + c(115)*ln_meat_p       + c(123)*ln_fish_p       + c(130)*ln_milk_p       + c(136)*ln_oils_p       + c(141)*ln_fruits_p     + c(142)*ln_vegetables_p + c(143)*ln_other_p      + c(144)*ln_sweets_p     + c(145)*ln_beverages_p  - (c(106)+c(115)+c(123)+c(130)+c(136)+c(141)+c(142)+c(143)+c(144)+c(145))*ln_alcohol_p

  {%sys_name}.append lhs_vegetables = c(7)  + c(17)*logQ + c(107)*ln_staples_p    + c(116)*ln_meat_p       + c(124)*ln_fish_p       + c(131)*ln_milk_p       + c(137)*ln_oils_p       + c(142)*ln_fruits_p     + c(146)*ln_vegetables_p + c(147)*ln_other_p      + c(148)*ln_sweets_p     + c(149)*ln_beverages_p  - (c(107)+c(116)+c(124)+c(131)+c(137)+c(142)+c(146)+c(147)+c(148)+c(149))*ln_alcohol_p

  {%sys_name}.append lhs_other      = c(8)  + c(18)*logQ + c(108)*ln_staples_p    + c(117)*ln_meat_p       + c(125)*ln_fish_p       + c(132)*ln_milk_p       + c(138)*ln_oils_p       + c(143)*ln_fruits_p     + c(147)*ln_vegetables_p + c(150)*ln_other_p      + c(151)*ln_sweets_p     + c(152)*ln_beverages_p  - (c(108)+c(117)+c(125)+c(132)+c(138)+c(143)+c(147)+c(150)+c(151)+c(152))*ln_alcohol_p

  {%sys_name}.append lhs_sweets     = c(9)  + c(19)*logQ + c(109)*ln_staples_p    + c(118)*ln_meat_p       + c(126)*ln_fish_p       + c(133)*ln_milk_p       + c(139)*ln_oils_p       + c(144)*ln_fruits_p     + c(148)*ln_vegetables_p + c(151)*ln_other_p      + c(153)*ln_sweets_p     + c(154)*ln_beverages_p  - (c(109)+c(118)+c(126)+c(133)+c(139)+c(144)+c(148)+c(151)+c(153)+c(154))*ln_alcohol_p

  {%sys_name}.append lhs_beverages  = c(10) + c(20)*logQ + c(110)*ln_staples_p    + c(119)*ln_meat_p       + c(127)*ln_fish_p       + c(134)*ln_milk_p       + c(140)*ln_oils_p       + c(145)*ln_fruits_p     + c(149)*ln_vegetables_p + c(152)*ln_other_p      + c(154)*ln_sweets_p     + c(155)*ln_beverages_p  - (c(110)+c(119)+c(127)+c(134)+c(140)+c(145)+c(149)+c(152)+c(154)+c(155))*ln_alcohol_p

  {%sys_name}.sur

  '-----------------------------------------------------------
  ' 7.2.3: Calculate sample-specific mean budget shares
  '-----------------------------------------------------------
  scalar w_staples    = @mean(staples_w)
  scalar w_meat       = @mean(meat_w)
  scalar w_fish       = @mean(fish_w)
  scalar w_milk       = @mean(milk_w)
  scalar w_oils       = @mean(oils_w)
  scalar w_fruits     = @mean(fruits_w)
  scalar w_vegetables = @mean(vegetables_w)
  scalar w_other      = @mean(other_w)
  scalar w_sweets     = @mean(sweets_w)
  scalar w_beverages  = @mean(beverages_w)
  scalar w_alcohol    = @mean(alcohol_w)
  
  ' Re-estimate with budget shares
  {%sys_name}.sur

  '-----------------------------------------------------------
  ' 7.2.4: Bootstrap for Symmetry Model
  '-----------------------------------------------------------
  ' WILD RESIDUAL BOOTSTRAP for Symmetry + Homogeneity Model
  ' Same methodology as Section 7.1.3, adapted for symmetric coefficient structure

  '-----------------------------------------------------------
  ' 7.2.4 (continued): Bootstrap configuration
  '-----------------------------------------------------------
  ' WILD RESIDUAL BOOTSTRAP for Symmetry + Homogeneity Model
  ' Same methodology as Section 7.1.3, adapted for symmetric coefficient structure

  '============================================
  ' RECOVER 11th COMMODITY & BOOTSTRAP SEs
  ' Wild residual bootstrap with common multiplier v_t across equations
  '============================================

  ' 7.2.4.1 Baseline estimation
  {%sys_name}.sur

  '-----------------------------------------------------------
  ' 7.2.4.2 Store baseline coefficients (including recovered 11th commodity)
  '-----------------------------------------------------------

  !ncoef_est = {%sys_name}.@ncoefs  ' Number of estimated coefficients
  !ncoef_total = !ncoef_est + 23                     ' Add 11th commodity: 1 intercept + 1 income + 11 price coefficients + 10 cross-price (pi_i,11)

  vector(!ncoef_total) b0

  ' Store estimated coefficients
  for !i = 1 to !ncoef_est
    b0(!i) = {%sys_name}.@coefs(!i)
  next

  ' Recover and store 11th commodity coefficients
  ' Position !ncoef_est+1: Intercept for Alcohol
  b0(!ncoef_est+1) = -(c(1) + c(2) + c(3) + c(4) + c(5) + c(6) + c(7) + c(8) + c(9) + c(10))

  ' Position !ncoef_est+2: Income coefficient for Alcohol
  b0(!ncoef_est+2) = -(c(11) + c(12) + c(13) + c(14) + c(15) + c(16) + c(17) + c(18) + c(19) + c(20))

  ' Position !ncoef_est+3 to !ncoef_est+12: Price coefficients for Alcohol (pi_11,1 to pi_11,10)
  ' With symmetry, these equal the negative of the homogeneity constraint sums from each equation

  ' pi_11,1 (Alcohol-Staples) - from equation 1
  b0(!ncoef_est+3) = -(c(101) + c(102) + c(103) + c(104) + c(105) + c(106) + c(107) + c(108) + c(109) + c(110))

  ' pi_11,2 (Alcohol-Meat) - from equation 2
  b0(!ncoef_est+4) = -(c(102) + c(111) + c(112) + c(113) + c(114) + c(115) + c(116) + c(117) + c(118) + c(119))

  ' pi_11,3 (Alcohol-Fish) - from equation 3
  b0(!ncoef_est+5) = -(c(103) + c(112) + c(120) + c(121) + c(122) + c(123) + c(124) + c(125) + c(126) + c(127))

  ' pi_11,4 (Alcohol-Milk) - from equation 4
  b0(!ncoef_est+6) = -(c(104) + c(113) + c(121) + c(128) + c(129) + c(130) + c(131) + c(132) + c(133) + c(134))

  ' pi_11,5 (Alcohol-Oils) - from equation 5
  b0(!ncoef_est+7) = -(c(105) + c(114) + c(122) + c(129) + c(135) + c(136) + c(137) + c(138) + c(139) + c(140))

  ' pi_11,6 (Alcohol-Fruits) - from equation 6
  b0(!ncoef_est+8) = -(c(106) + c(115) + c(123) + c(130) + c(136) + c(141) + c(142) + c(143) + c(144) + c(145))

  ' pi_11,7 (Alcohol-Vegetables) - from equation 7
  b0(!ncoef_est+9) = -(c(107) + c(116) + c(124) + c(131) + c(137) + c(142) + c(146) + c(147) + c(148) + c(149))

  ' pi_11,8 (Alcohol-Other) - from equation 8
  b0(!ncoef_est+10) = -(c(108) + c(117) + c(125) + c(132) + c(138) + c(143) + c(147) + c(150) + c(151) + c(152))

  ' pi_11,9 (Alcohol-Sweets) - from equation 9
  b0(!ncoef_est+11) = -(c(109) + c(118) + c(126) + c(133) + c(139) + c(144) + c(148) + c(151) + c(153) + c(154))

  ' pi_11,10 (Alcohol-Beverages) - from equation 10
  b0(!ncoef_est+12) = -(c(110) + c(119) + c(127) + c(134) + c(140) + c(145) + c(149) + c(152) + c(154) + c(155))

  ' Position !ncoef_est+13: pi_11,11 (Alcohol own-price) - from homogeneity constraint
  b0(!ncoef_est+13) = -(b0(!ncoef_est+3) + b0(!ncoef_est+4) + b0(!ncoef_est+5) + b0(!ncoef_est+6) + b0(!ncoef_est+7) + b0(!ncoef_est+8) + b0(!ncoef_est+9) + b0(!ncoef_est+10) + b0(!ncoef_est+11) + b0(!ncoef_est+12))

  ' Positions !ncoef_est+14 to !ncoef_est+23: Cross-price coefficients (pi_i,11 for i=1..10)
  ' These represent how each food commodity's demand responds to alcohol price
  ' From homogeneity constraint for each equation i: SUM_j pi_i,j = 0
  ' So pi_i,11 = -(pi_i,1 + pi_i,2 + ... + pi_i,10)

  ' pi_1,11 (Staples response to Alcohol price) - from equation 1
  b0(!ncoef_est+14) = -(c(101) + c(102) + c(103) + c(104) + c(105) + c(106) + c(107) + c(108) + c(109) + c(110))

  ' pi_2,11 (Meat response to Alcohol price) - from equation 2
  b0(!ncoef_est+15) = -(c(102) + c(111) + c(112) + c(113) + c(114) + c(115) + c(116) + c(117) + c(118) + c(119))

  ' pi_3,11 (Fish response to Alcohol price) - from equation 3
  b0(!ncoef_est+16) = -(c(103) + c(112) + c(120) + c(121) + c(122) + c(123) + c(124) + c(125) + c(126) + c(127))

  ' pi_4,11 (Milk response to Alcohol price) - from equation 4
  b0(!ncoef_est+17) = -(c(104) + c(113) + c(121) + c(128) + c(129) + c(130) + c(131) + c(132) + c(133) + c(134))

  ' pi_5,11 (Oils response to Alcohol price) - from equation 5
  b0(!ncoef_est+18) = -(c(105) + c(114) + c(122) + c(129) + c(135) + c(136) + c(137) + c(138) + c(139) + c(140))

  ' pi_6,11 (Fruits response to Alcohol price) - from equation 6
  b0(!ncoef_est+19) = -(c(106) + c(115) + c(123) + c(130) + c(136) + c(141) + c(142) + c(143) + c(144) + c(145))

  ' pi_7,11 (Vegetables response to Alcohol price) - from equation 7
  b0(!ncoef_est+20) = -(c(107) + c(116) + c(124) + c(131) + c(137) + c(142) + c(146) + c(147) + c(148) + c(149))

  ' pi_8,11 (Other response to Alcohol price) - from equation 8
  b0(!ncoef_est+21) = -(c(108) + c(117) + c(125) + c(132) + c(138) + c(143) + c(147) + c(150) + c(151) + c(152))

  ' pi_9,11 (Sweets response to Alcohol price) - from equation 9
  b0(!ncoef_est+22) = -(c(109) + c(118) + c(126) + c(133) + c(139) + c(144) + c(148) + c(151) + c(153) + c(154))

  ' pi_10,11 (Beverages response to Alcohol price) - from equation 10
  b0(!ncoef_est+23) = -(c(110) + c(119) + c(127) + c(134) + c(140) + c(145) + c(149) + c(152) + c(154) + c(155))


  '-----------------------------------------------------------
  ' 7.2.4.3 Make residuals and fitted values for each equation
  '-----------------------------------------------------------
  {%sys_name}.makeresids res_staples res_meat res_fish res_milk res_oils res_fruits res_vegetables res_other res_sweets res_beverages

  series fit_staples    = lhs_staples    - res_staples
  series fit_meat       = lhs_meat       - res_meat
  series fit_fish       = lhs_fish       - res_fish
  series fit_milk       = lhs_milk       - res_milk
  series fit_oils       = lhs_oils       - res_oils
  series fit_fruits     = lhs_fruits     - res_fruits
  series fit_vegetables = lhs_vegetables - res_vegetables
  series fit_other      = lhs_other      - res_other
  series fit_sweets     = lhs_sweets     - res_sweets
  series fit_beverages  = lhs_beverages  - res_beverages

  ' Backup original LHS
  series lhs_staples_orig    = lhs_staples
  series lhs_meat_orig       = lhs_meat
  series lhs_fish_orig       = lhs_fish
  series lhs_milk_orig       = lhs_milk
  series lhs_oils_orig       = lhs_oils
  series lhs_fruits_orig     = lhs_fruits
  series lhs_vegetables_orig = lhs_vegetables
  series lhs_other_orig      = lhs_other
  series lhs_sweets_orig     = lhs_sweets
  series lhs_beverages_orig  = lhs_beverages


  '-----------------------------------------------------------
  ' 7.2.4.4 Bootstrap loop
  '-----------------------------------------------------------
  matrix(!nboot, !ncoef_total) boot_coefs

  for !r = 1 to !nboot

    ' Wild-bootstrap multiplier v_t ~ Rademacher(1)
    series wild = 2*(rnd>0.5) - 1

    ' Construct bootstrap LHS for each equation
    series lhs_staples    = fit_staples    + res_staples*wild
    series lhs_meat       = fit_meat       + res_meat*wild
    series lhs_fish       = fit_fish       + res_fish*wild
    series lhs_milk       = fit_milk       + res_milk*wild
    series lhs_oils       = fit_oils       + res_oils*wild
    series lhs_fruits     = fit_fruits     + res_fruits*wild
    series lhs_vegetables = fit_vegetables + res_vegetables*wild
    series lhs_other      = fit_other      + res_other*wild
    series lhs_sweets     = fit_sweets     + res_sweets*wild
    series lhs_beverages  = fit_beverages  + res_beverages*wild

    ' Re-estimate system on bootstrap sample
    {%sys_name}.sur

    ' Store estimated coefficients
    for !k = 1 to !ncoef_est
      boot_coefs(!r, !k) = {%sys_name}.@coefs(!k)
    next

    ' Recover and store 11th commodity coefficients for this bootstrap iteration
    ' Intercept for Alcohol
    boot_coefs(!r, !ncoef_est+1) = -(c(1) + c(2) + c(3) + c(4) + c(5) + c(6) + c(7) + c(8) + c(9) + c(10))

    ' Income coefficient for Alcohol
    boot_coefs(!r, !ncoef_est+2) = -(c(11) + c(12) + c(13) + c(14) + c(15) + c(16) + c(17) + c(18) + c(19) + c(20))

    ' Price coefficients for Alcohol (pi_11,1 to pi_11,10)
    boot_coefs(!r, !ncoef_est+3) = -(c(101) + c(102) + c(103) + c(104) + c(105) + c(106) + c(107) + c(108) + c(109) + c(110))
    boot_coefs(!r, !ncoef_est+4) = -(c(102) + c(111) + c(112) + c(113) + c(114) + c(115) + c(116) + c(117) + c(118) + c(119))
    boot_coefs(!r, !ncoef_est+5) = -(c(103) + c(112) + c(120) + c(121) + c(122) + c(123) + c(124) + c(125) + c(126) + c(127))
    boot_coefs(!r, !ncoef_est+6) = -(c(104) + c(113) + c(121) + c(128) + c(129) + c(130) + c(131) + c(132) + c(133) + c(134))
    boot_coefs(!r, !ncoef_est+7) = -(c(105) + c(114) + c(122) + c(129) + c(135) + c(136) + c(137) + c(138) + c(139) + c(140))
    boot_coefs(!r, !ncoef_est+8) = -(c(106) + c(115) + c(123) + c(130) + c(136) + c(141) + c(142) + c(143) + c(144) + c(145))
    boot_coefs(!r, !ncoef_est+9) = -(c(107) + c(116) + c(124) + c(131) + c(137) + c(142) + c(146) + c(147) + c(148) + c(149))
    boot_coefs(!r, !ncoef_est+10) = -(c(108) + c(117) + c(125) + c(132) + c(138) + c(143) + c(147) + c(150) + c(151) + c(152))
    boot_coefs(!r, !ncoef_est+11) = -(c(109) + c(118) + c(126) + c(133) + c(139) + c(144) + c(148) + c(151) + c(153) + c(154))
    boot_coefs(!r, !ncoef_est+12) = -(c(110) + c(119) + c(127) + c(134) + c(140) + c(145) + c(149) + c(152) + c(154) + c(155))

    ' pi_11,11 (Alcohol own-price) - from homogeneity constraint
    boot_coefs(!r, !ncoef_est+13) = -(boot_coefs(!r, !ncoef_est+3) + boot_coefs(!r, !ncoef_est+4) + boot_coefs(!r, !ncoef_est+5) + boot_coefs(!r, !ncoef_est+6) + boot_coefs(!r, !ncoef_est+7) + boot_coefs(!r, !ncoef_est+8) + boot_coefs(!r, !ncoef_est+9) + boot_coefs(!r, !ncoef_est+10) + boot_coefs(!r, !ncoef_est+11) + boot_coefs(!r, !ncoef_est+12))

    ' Cross-price coefficients (pi_i,11 for i=1..10) - food commodities' response to alcohol price
    boot_coefs(!r, !ncoef_est+14) = -(c(101) + c(102) + c(103) + c(104) + c(105) + c(106) + c(107) + c(108) + c(109) + c(110))
    boot_coefs(!r, !ncoef_est+15) = -(c(102) + c(111) + c(112) + c(113) + c(114) + c(115) + c(116) + c(117) + c(118) + c(119))
    boot_coefs(!r, !ncoef_est+16) = -(c(103) + c(112) + c(120) + c(121) + c(122) + c(123) + c(124) + c(125) + c(126) + c(127))
    boot_coefs(!r, !ncoef_est+17) = -(c(104) + c(113) + c(121) + c(128) + c(129) + c(130) + c(131) + c(132) + c(133) + c(134))
    boot_coefs(!r, !ncoef_est+18) = -(c(105) + c(114) + c(122) + c(129) + c(135) + c(136) + c(137) + c(138) + c(139) + c(140))
    boot_coefs(!r, !ncoef_est+19) = -(c(106) + c(115) + c(123) + c(130) + c(136) + c(141) + c(142) + c(143) + c(144) + c(145))
    boot_coefs(!r, !ncoef_est+20) = -(c(107) + c(116) + c(124) + c(131) + c(137) + c(142) + c(146) + c(147) + c(148) + c(149))
    boot_coefs(!r, !ncoef_est+21) = -(c(108) + c(117) + c(125) + c(132) + c(138) + c(143) + c(147) + c(150) + c(151) + c(152))
    boot_coefs(!r, !ncoef_est+22) = -(c(109) + c(118) + c(126) + c(133) + c(139) + c(144) + c(148) + c(151) + c(153) + c(154))
    boot_coefs(!r, !ncoef_est+23) = -(c(110) + c(119) + c(127) + c(134) + c(140) + c(145) + c(149) + c(152) + c(154) + c(155))

  next


  '-----------------------------------------------------------
  ' 7.2.4.5 Compute bootstrap means and standard errors
  '-----------------------------------------------------------
  vector(!ncoef_total) boot_mean = @cmean(boot_coefs)
  vector(!ncoef_total) boot_se = @cstdev(boot_coefs)

  ' Put results into coefficient vectors with sample-specific suffix
  %coef_suff = coef_suffix_symmetry(!s)
  coef(!ncoef_total) boot_mean_coef_symmetry_{%coef_suff}
  coef(!ncoef_total) boot_se_coef_symmetry_{%coef_suff}
  boot_mean_coef_symmetry_{%coef_suff} = boot_mean
  boot_se_coef_symmetry_{%coef_suff} = boot_se

  ' Save full bootstrap coefficient matrix for downstream use (e.g., Section 14 Marshallian CPE SEs)
  matrix boot_coefs_symmetry_{%coef_suff} = boot_coefs


  '-----------------------------------------------------------
  ' 7.2.4.6 Calculate t-statistics and p-values for all coefficients
  '-----------------------------------------------------------
  scalar df_rot = {%sys_name}.@regobs - !ncoef_est
  vector(!ncoef_total) boot_tstat
  vector(!ncoef_total) boot_pval

  for !k = 1 to !ncoef_total
    boot_tstat(!k) = b0(!k) / boot_se(!k)
    boot_pval(!k) = 2*(1 - @ctdist(@abs(boot_tstat(!k)), df_rot))
  next

  coef(!ncoef_total) boot_tstat_coef_symmetry_{%coef_suff}
  coef(!ncoef_total) boot_pval_coef_symmetry_{%coef_suff}
  boot_tstat_coef_symmetry_{%coef_suff} = boot_tstat
  boot_pval_coef_symmetry_{%coef_suff} = boot_pval


  '-----------------------------------------------------------
  ' 7.2.4.7 Create comprehensive table for Alcohol (11th commodity) coefficients
  '-----------------------------------------------------------
  %tbl_name = table_name_symmetry(!s)
  table {%tbl_name}
  {%tbl_name}(1,1) = "Alcohol (11th commodity) - All Coefficients RECOVERED (Symmetry + Homogeneity) - " + sample_label_symmetry(!s)
  {%tbl_name}(2,1) = "Parameter"
  {%tbl_name}(2,2) = "Coefficient"
  {%tbl_name}(2,3) = "Boot SE"
  {%tbl_name}(2,4) = "t-Statistic"
  {%tbl_name}(2,5) = "Prob"

  !row = 3

  ' Intercept
  {%tbl_name}(!row, 1) = "Intercept (alpha_11)"
  {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+1))
  {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+1))
  {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+1))
  {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+1))
  !row = !row + 1

  ' Income coefficient
  {%tbl_name}(!row, 1) = "Income (beta_11)"
  {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+2))
  {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+2))
  {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+2))
  {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+2))
  !row = !row + 1

  ' Blank row
  !row = !row + 1

  ' Price coefficients header
  {%tbl_name}(!row, 1) = "Price Coefficients:"
  !row = !row + 1

  ' Price coefficient names
  svector(11) price_names
  price_names(1) = "Staples"
  price_names(2) = "Meat"
  price_names(3) = "Fish"
  price_names(4) = "Milk"
  price_names(5) = "Oils"
  price_names(6) = "Fruits"
  price_names(7) = "Vegetables"
  price_names(8) = "Other"
  price_names(9) = "Sweets"
  price_names(10) = "Beverages"
  price_names(11) = "Alcohol (own)"

  ' Price coefficients pi_11,1 to pi_11,11 (Alcohol equation coefficients)
  for !i = 1 to 11
    {%tbl_name}(!row, 1) = "pi_11," + @str(!i) + " (" + price_names(!i) + ")"
    {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+2+!i))
    {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+2+!i))
    {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+2+!i))
    {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+2+!i))
    !row = !row + 1
  next

  ' Blank row
  !row = !row + 1

  ' Food commodities' response to Alcohol price header
  {%tbl_name}(!row, 1) = "Food Commodities' Response to Alcohol Price:"
  !row = !row + 1

  ' Commodity names for pi_i,11
  svector(10) commodity_names
  commodity_names(1) = "Staples"
  commodity_names(2) = "Meat"
  commodity_names(3) = "Fish"
  commodity_names(4) = "Milk"
  commodity_names(5) = "Oils"
  commodity_names(6) = "Fruits"
  commodity_names(7) = "Vegetables"
  commodity_names(8) = "Other"
  commodity_names(9) = "Sweets"
  commodity_names(10) = "Beverages"

  ' Price coefficients pi_1,11 to pi_10,11 (Food commodities' response to Alcohol price)
  for !i = 1 to 10
    {%tbl_name}(!row, 1) = "pi_" + @str(!i) + ",11 (" + commodity_names(!i) + " to Alcohol)"
    {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+13+!i))
    {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+13+!i))
    {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+13+!i))
    {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+13+!i))
    !row = !row + 1
  next


  '-----------------------------------------------------------
  ' 7.2.4.8 Restore baseline setup
  '-----------------------------------------------------------
  ' Restore original LHS series
  series lhs_staples    = lhs_staples_orig
  series lhs_meat       = lhs_meat_orig
  series lhs_fish       = lhs_fish_orig
  series lhs_milk       = lhs_milk_orig
  series lhs_oils       = lhs_oils_orig
  series lhs_fruits     = lhs_fruits_orig
  series lhs_vegetables = lhs_vegetables_orig
  series lhs_other      = lhs_other_orig
  series lhs_sweets     = lhs_sweets_orig
  series lhs_beverages  = lhs_beverages_orig

  ' Re-run baseline estimation
  {%sys_name}.sur


  '===========================================================
  ' 7.2.5: CALCULATE INCOME AND OWN-PRICE ELASTICITIES
  '===========================================================
  ' Based on symmetric Rotterdam model estimated for this sample
  '
  ' Formulas:
  '   Income elasticity:             eta_i = 1 + (beta_i / w_i)
  '   Hicksian own-price elasticity: eps_ii^h = pi_ii / w_i
  '
  ' Standard errors (delta method):
  '   SE(eta_i) = SE(beta_i) / w_i
  '   SE(eps_ii^h) = SE(pi_ii) / w_i
  '
  ' Interpretation:
  '   eta_i > 1: Luxury good (demand increases faster than income)
  '   eta_i < 1: Necessity (demand increases slower than income)
  '   eps_ii^h < 0: Normal good (negative own-price response)
  '   |eps_ii^h|: Price sensitivity (larger = more responsive to price changes)

  '-----------------------------------------------------------
  ' 7.2.5.1 Extract Income Coefficients (beta_i)
  '-----------------------------------------------------------

  ' Estimated coefficients for 10 goods (c(11) to c(20))
  scalar beta_staples_est    = c(11)
  scalar beta_meat_est       = c(12)
  scalar beta_fish_est       = c(13)
  scalar beta_milk_est       = c(14)
  scalar beta_oils_est       = c(15)
  scalar beta_fruits_est     = c(16)
  scalar beta_vegetables_est = c(17)
  scalar beta_other_est      = c(18)
  scalar beta_sweets_est     = c(19)
  scalar beta_beverages_est  = c(20)

  ' Recover 11th good (Alcohol) by adding-up constraint: SUM(beta_i) = 0
  scalar beta_alcohol_est = -(beta_staples_est + beta_meat_est + beta_fish_est + beta_milk_est + beta_oils_est + beta_fruits_est + beta_vegetables_est + beta_other_est + beta_sweets_est + beta_beverages_est)


  '-----------------------------------------------------------
  ' 7.2.5.2 Extract Own-Price Coefficients (pi_ii) - Diagonal Elements
  '-----------------------------------------------------------

  ' Own-price coefficients from symmetric model (diagonal elements)
  scalar pi_staples_staples       = c(101)  ' pi_1,1
  scalar pi_meat_meat             = c(111)  ' pi_2,2
  scalar pi_fish_fish             = c(120)  ' pi_3,3
  scalar pi_milk_milk             = c(128)  ' pi_4,4
  scalar pi_oils_oils             = c(135)  ' pi_5,5
  scalar pi_fruits_fruits         = c(141)  ' pi_6,6
  scalar pi_vegetables_vegetables = c(146)  ' pi_7,7
  scalar pi_other_other           = c(150)  ' pi_8,8
  scalar pi_sweets_sweets         = c(153)  ' pi_9,9
  scalar pi_beverages_beverages   = c(155)  ' pi_10,10

  ' Recover pi_11,11 (Alcohol own-price) from homogeneity constraint
  ' First get pi_11,j for j=1 to 10 (cross-price effects with Alcohol)
  scalar pi_alcohol_staples    = -(c(101) + c(102) + c(103) + c(104) + c(105) + c(106) + c(107) + c(108) + c(109) + c(110))
  scalar pi_alcohol_meat       = -(c(102) + c(111) + c(112) + c(113) + c(114) + c(115) + c(116) + c(117) + c(118) + c(119))
  scalar pi_alcohol_fish       = -(c(103) + c(112) + c(120) + c(121) + c(122) + c(123) + c(124) + c(125) + c(126) + c(127))
  scalar pi_alcohol_milk       = -(c(104) + c(113) + c(121) + c(128) + c(129) + c(130) + c(131) + c(132) + c(133) + c(134))
  scalar pi_alcohol_oils       = -(c(105) + c(114) + c(122) + c(129) + c(135) + c(136) + c(137) + c(138) + c(139) + c(140))
  scalar pi_alcohol_fruits     = -(c(106) + c(115) + c(123) + c(130) + c(136) + c(141) + c(142) + c(143) + c(144) + c(145))
  scalar pi_alcohol_vegetables = -(c(107) + c(116) + c(124) + c(131) + c(137) + c(142) + c(146) + c(147) + c(148) + c(149))
  scalar pi_alcohol_other      = -(c(108) + c(117) + c(125) + c(132) + c(138) + c(143) + c(147) + c(150) + c(151) + c(152))
  scalar pi_alcohol_sweets     = -(c(109) + c(118) + c(126) + c(133) + c(139) + c(144) + c(148) + c(151) + c(153) + c(154))
  scalar pi_alcohol_beverages  = -(c(110) + c(119) + c(127) + c(134) + c(140) + c(145) + c(149) + c(152) + c(154) + c(155))

  ' Now get pi_11,11 (Alcohol own-price) from homogeneity: SUM_j pi_11,j = 0
  scalar pi_alcohol_alcohol = -(pi_alcohol_staples + pi_alcohol_meat + pi_alcohol_fish + pi_alcohol_milk + pi_alcohol_oils + pi_alcohol_fruits + pi_alcohol_vegetables + pi_alcohol_other + pi_alcohol_sweets + pi_alcohol_beverages)


  '-----------------------------------------------------------
  ' 7.2.5.3 Calculate Income Elasticities
  ' Formula: eta_i = 1 + (beta_i / w_i)
  '-----------------------------------------------------------

  scalar eta_staples    = 1 + (beta_staples_est / w_staples)
  scalar eta_meat       = 1 + (beta_meat_est / w_meat)
  scalar eta_fish       = 1 + (beta_fish_est / w_fish)
  scalar eta_milk       = 1 + (beta_milk_est / w_milk)
  scalar eta_oils       = 1 + (beta_oils_est / w_oils)
  scalar eta_fruits     = 1 + (beta_fruits_est / w_fruits)
  scalar eta_vegetables = 1 + (beta_vegetables_est / w_vegetables)
  scalar eta_other      = 1 + (beta_other_est / w_other)
  scalar eta_sweets     = 1 + (beta_sweets_est / w_sweets)
  scalar eta_beverages  = 1 + (beta_beverages_est / w_beverages)
  scalar eta_alcohol    = 1 + (beta_alcohol_est / w_alcohol)


  '-----------------------------------------------------------
  ' 7.2.5.4 Calculate Hicksian (Compensated) Own-Price Elasticities
  ' Formula: eps_ii^h = pi_ii / w_i
  '-----------------------------------------------------------

  scalar eps_h_staples    = pi_staples_staples / w_staples
  scalar eps_h_meat       = pi_meat_meat / w_meat
  scalar eps_h_fish       = pi_fish_fish / w_fish
  scalar eps_h_milk       = pi_milk_milk / w_milk
  scalar eps_h_oils       = pi_oils_oils / w_oils
  scalar eps_h_fruits     = pi_fruits_fruits / w_fruits
  scalar eps_h_vegetables = pi_vegetables_vegetables / w_vegetables
  scalar eps_h_other      = pi_other_other / w_other
  scalar eps_h_sweets     = pi_sweets_sweets / w_sweets
  scalar eps_h_beverages  = pi_beverages_beverages / w_beverages
  scalar eps_h_alcohol    = pi_alcohol_alcohol / w_alcohol


  '-----------------------------------------------------------
  ' 7.2.5.5 Calculate Standard Errors for Elasticities (Bootstrap Method)
  '-----------------------------------------------------------
  ' BOOTSTRAP SE CALCULATION - same method as Engel curve section
  '
  ' Method: Calculate elasticity for each bootstrap replication,
  ' then compute SE as standard deviation across replications
  '
  ' For income elasticity: eta_i = 1 + (beta_i / w_i)
  ' For own-price elasticity: eps_ii^h = pi_ii / w_i
  '
  ' This method captures full nonlinearity and correlation structure

  '-----------------------------------------------------------
  ' 7.2.5.5.1: Initialize bootstrap elasticity storage
  '-----------------------------------------------------------
  matrix(!nboot, 11) boot_eta         ' Income elasticities
  matrix(!nboot, 11) boot_eps_h       ' Hicksian own-price elasticities

  '-----------------------------------------------------------
  ' 7.2.5.5.2: Calculate elasticities for each bootstrap replication
  '-----------------------------------------------------------
  for !r = 1 to !nboot

    ' Extract beta coefficients from this bootstrap replication
    scalar beta_staples_boot    = boot_coefs(!r, 11)
    scalar beta_meat_boot       = boot_coefs(!r, 12)
    scalar beta_fish_boot       = boot_coefs(!r, 13)
    scalar beta_milk_boot       = boot_coefs(!r, 14)
    scalar beta_oils_boot       = boot_coefs(!r, 15)
    scalar beta_fruits_boot     = boot_coefs(!r, 16)
    scalar beta_vegetables_boot = boot_coefs(!r, 17)
    scalar beta_other_boot      = boot_coefs(!r, 18)
    scalar beta_sweets_boot     = boot_coefs(!r, 19)
    scalar beta_beverages_boot  = boot_coefs(!r, 20)
    scalar beta_alcohol_boot    = boot_coefs(!r, !ncoef_est+2)

    ' Extract own-price coefficients from this bootstrap replication
    scalar pi_staples_staples_boot       = boot_coefs(!r, 21)
    scalar pi_meat_meat_boot             = boot_coefs(!r, 31)
    scalar pi_fish_fish_boot             = boot_coefs(!r, 40)
    scalar pi_milk_milk_boot             = boot_coefs(!r, 48)
    scalar pi_oils_oils_boot             = boot_coefs(!r, 55)
    scalar pi_fruits_fruits_boot         = boot_coefs(!r, 61)
    scalar pi_vegetables_vegetables_boot = boot_coefs(!r, 66)
    scalar pi_other_other_boot           = boot_coefs(!r, 70)
    scalar pi_sweets_sweets_boot         = boot_coefs(!r, 73)
    scalar pi_beverages_beverages_boot   = boot_coefs(!r, 75)
    scalar pi_alcohol_alcohol_boot       = boot_coefs(!r, !ncoef_est+13)

    ' Calculate income elasticities for this replication
    boot_eta(!r, 1)  = 1 + (beta_staples_boot / w_staples)
    boot_eta(!r, 2)  = 1 + (beta_meat_boot / w_meat)
    boot_eta(!r, 3)  = 1 + (beta_fish_boot / w_fish)
    boot_eta(!r, 4)  = 1 + (beta_milk_boot / w_milk)
    boot_eta(!r, 5)  = 1 + (beta_oils_boot / w_oils)
    boot_eta(!r, 6)  = 1 + (beta_fruits_boot / w_fruits)
    boot_eta(!r, 7)  = 1 + (beta_vegetables_boot / w_vegetables)
    boot_eta(!r, 8)  = 1 + (beta_other_boot / w_other)
    boot_eta(!r, 9)  = 1 + (beta_sweets_boot / w_sweets)
    boot_eta(!r, 10) = 1 + (beta_beverages_boot / w_beverages)
    boot_eta(!r, 11) = 1 + (beta_alcohol_boot / w_alcohol)

    ' Calculate Hicksian own-price elasticities for this replication
    boot_eps_h(!r, 1)  = pi_staples_staples_boot / w_staples
    boot_eps_h(!r, 2)  = pi_meat_meat_boot / w_meat
    boot_eps_h(!r, 3)  = pi_fish_fish_boot / w_fish
    boot_eps_h(!r, 4)  = pi_milk_milk_boot / w_milk
    boot_eps_h(!r, 5)  = pi_oils_oils_boot / w_oils
    boot_eps_h(!r, 6)  = pi_fruits_fruits_boot / w_fruits
    boot_eps_h(!r, 7)  = pi_vegetables_vegetables_boot / w_vegetables
    boot_eps_h(!r, 8)  = pi_other_other_boot / w_other
    boot_eps_h(!r, 9)  = pi_sweets_sweets_boot / w_sweets
    boot_eps_h(!r, 10) = pi_beverages_beverages_boot / w_beverages
    boot_eps_h(!r, 11) = pi_alcohol_alcohol_boot / w_alcohol

  next

  '-----------------------------------------------------------
  ' 7.2.5.5.3: Calculate bootstrap standard errors (column-wise standard deviation)
  '-----------------------------------------------------------
  vector(11) se_eta_boot = @cstdev(boot_eta)
  vector(11) se_eps_h_boot = @cstdev(boot_eps_h)

  ' Store individual SEs for income elasticities
  scalar se_eta_staples    = se_eta_boot(1)
  scalar se_eta_meat       = se_eta_boot(2)
  scalar se_eta_fish       = se_eta_boot(3)
  scalar se_eta_milk       = se_eta_boot(4)
  scalar se_eta_oils       = se_eta_boot(5)
  scalar se_eta_fruits     = se_eta_boot(6)
  scalar se_eta_vegetables = se_eta_boot(7)
  scalar se_eta_other      = se_eta_boot(8)
  scalar se_eta_sweets     = se_eta_boot(9)
  scalar se_eta_beverages  = se_eta_boot(10)
  scalar se_eta_alcohol    = se_eta_boot(11)

  ' Store individual SEs for own-price elasticities
  scalar se_eps_h_staples    = se_eps_h_boot(1)
  scalar se_eps_h_meat       = se_eps_h_boot(2)
  scalar se_eps_h_fish       = se_eps_h_boot(3)
  scalar se_eps_h_milk       = se_eps_h_boot(4)
  scalar se_eps_h_oils       = se_eps_h_boot(5)
  scalar se_eps_h_fruits     = se_eps_h_boot(6)
  scalar se_eps_h_vegetables = se_eps_h_boot(7)
  scalar se_eps_h_other      = se_eps_h_boot(8)
  scalar se_eps_h_sweets     = se_eps_h_boot(9)
  scalar se_eps_h_beverages  = se_eps_h_boot(10)
  scalar se_eps_h_alcohol    = se_eps_h_boot(11)


  '-----------------------------------------------------------
  ' 7.2.5.6 Create Elasticity Table
  '-----------------------------------------------------------

  ' Define elasticity table name for this sample
  svector(3) elast_table_name
  elast_table_name(1) = "table_elast_symmetry_low_exp"
  elast_table_name(2) = "table_elast_symmetry_high_exp"
  elast_table_name(3) = "table_elast_symmetry_pooled"

  %elast_tbl = elast_table_name(!s)
  table {%elast_tbl}

  ' Title and headers
  {%elast_tbl}(1,1) = "Income and Own-Price Elasticities - " + sample_label_symmetry(!s)
  {%elast_tbl}(2,1) = "Evaluated at sample mean budget shares (Symmetric Rotterdam Model)"
  {%elast_tbl}(3,1) = " "

  {%elast_tbl}(4,1) = "Commodity"
  {%elast_tbl}(4,2) = "Budget Share"
  {%elast_tbl}(4,3) = "Income Elast."
  {%elast_tbl}(4,4) = "SE(Income)"
  {%elast_tbl}(4,5) = "Own-Price Elast."
  {%elast_tbl}(4,6) = "SE(Own-Price)"

  !row = 5

  ' Staples
  {%elast_tbl}(!row, 1) = "Staples"
  {%elast_tbl}(!row, 2) = @str(w_staples, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_staples, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_staples, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_staples, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_staples, "f.4")
  !row = !row + 1

  ' Meat
  {%elast_tbl}(!row, 1) = "Meat"
  {%elast_tbl}(!row, 2) = @str(w_meat, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_meat, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_meat, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_meat, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_meat, "f.4")
  !row = !row + 1

  ' Fish
  {%elast_tbl}(!row, 1) = "Fish"
  {%elast_tbl}(!row, 2) = @str(w_fish, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_fish, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_fish, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_fish, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_fish, "f.4")
  !row = !row + 1

  ' Milk
  {%elast_tbl}(!row, 1) = "Milk"
  {%elast_tbl}(!row, 2) = @str(w_milk, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_milk, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_milk, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_milk, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_milk, "f.4")
  !row = !row + 1

  ' Oils & Fats
  {%elast_tbl}(!row, 1) = "Oils & Fats"
  {%elast_tbl}(!row, 2) = @str(w_oils, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_oils, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_oils, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_oils, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_oils, "f.4")
  !row = !row + 1

  ' Fruits
  {%elast_tbl}(!row, 1) = "Fruits"
  {%elast_tbl}(!row, 2) = @str(w_fruits, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_fruits, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_fruits, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_fruits, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_fruits, "f.4")
  !row = !row + 1

  ' Vegetables
  {%elast_tbl}(!row, 1) = "Vegetables"
  {%elast_tbl}(!row, 2) = @str(w_vegetables, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_vegetables, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_vegetables, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_vegetables, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_vegetables, "f.4")
  !row = !row + 1

  ' Other Food
  {%elast_tbl}(!row, 1) = "Other Food"
  {%elast_tbl}(!row, 2) = @str(w_other, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_other, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_other, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_other, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_other, "f.4")
  !row = !row + 1

  ' Sweets
  {%elast_tbl}(!row, 1) = "Sweets"
  {%elast_tbl}(!row, 2) = @str(w_sweets, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_sweets, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_sweets, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_sweets, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_sweets, "f.4")
  !row = !row + 1

  ' Beverages
  {%elast_tbl}(!row, 1) = "Beverages"
  {%elast_tbl}(!row, 2) = @str(w_beverages, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_beverages, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_beverages, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_beverages, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_beverages, "f.4")
  !row = !row + 1

  ' Alcohol
  {%elast_tbl}(!row, 1) = "Alcohol"
  {%elast_tbl}(!row, 2) = @str(w_alcohol, "f.4")
  {%elast_tbl}(!row, 3) = @str(eta_alcohol, "f.4")
  {%elast_tbl}(!row, 4) = @str(se_eta_alcohol, "f.4")
  {%elast_tbl}(!row, 5) = @str(eps_h_alcohol, "f.4")
  {%elast_tbl}(!row, 6) = @str(se_eps_h_alcohol, "f.4")
  !row = !row + 1

  ' Add footer note
  !row = !row + 1
  {%elast_tbl}(!row, 1) = "Note: Own-price elasticities are Hicksian (compensated). SE computed via wild residual bootstrap (" + @str(!nboot, "f.0") + " replications)."

next

' Restore pooled sample for subsequent sections
smpl @all if year=2017 or year=2021


'----------------------------
' 7.3 PI Rotterdam Model with Endogenous Beta - LOOP SETUP
'----------------------------
' PREFERENCE INDEPENDENCE (PI) RESTRICTION
'
' Specification: pi_ij = phi  x  theta_i  x  theta_j where theta_i = w_i + beta_i
' This reduces the full price matrix to a single substitution parameter phi
'
' Model form: w_i(ln q_i - ln Q) = alpha_i + beta_i*logQ + phi*theta_i*(ln p_i - Pp) + e_i
'   where Pp = SUM(theta_j  x  ln p_j) is the Frisch price index
'
' Economic interpretation:
'   - All goods are preference-independent (no specific substitution/complementarity)
'   - Substitution patterns determined solely by marginal budget shares
'   - phi < 0 indicates normal substitution response to relative prices
'
' Coefficient numbering:
'   Intercepts: c(1) to c(10)   - alpha_1 to alpha_10
'   Income:     c(11) to c(20)  - beta_1 to beta_10
'   Price:      c(21)           - phi (single substitution parameter)
'
' Note: Income coefficients beta_i are treated as endogenous (estimated jointly with phi)
' Starting values initialized from Engel curve estimates

' Estimate PI model for multiple sample selections:
'   1. Low Expenditure (Q1 & Q2)
'   2. High Expenditure (Q3 & Q4)
'   3. Pooled (2017 & 2021)

!n_samples_pi = 3

' Create string vectors for system names and labels
svector(!n_samples_pi) system_name_pi
svector(!n_samples_pi) table_name_pi
svector(!n_samples_pi) sample_label_pi

' Define system names for each sample
system_name_pi(1) = "Rot_PI_beta_endog_low_exp"
system_name_pi(2) = "Rot_PI_beta_endog_high_exp"
system_name_pi(3) = "Rot_PI_beta_endog_pooled"

' Define table names for each sample
table_name_pi(1) = "table_pi_alcohol_coefs_low_exp"
table_name_pi(2) = "table_pi_alcohol_coefs_high_exp"
table_name_pi(3) = "table_pi_alcohol_coefs_pooled"

' Define labels for table titles
sample_label_pi(1) = "Low Expenditure (Q1 & Q2)"
sample_label_pi(2) = "High Expenditure (Q3 & Q4)"
sample_label_pi(3) = "Pooled (2017 & 2021)"

' Define coefficient suffix for bootstrap SE variable naming
svector(!n_samples_pi) coef_suffix_pi
coef_suffix_pi(1) = "low_exp"
coef_suffix_pi(2) = "high_exp"
coef_suffix_pi(3) = "pooled"


'===========================================================
' BEGIN LOOP: Estimate PI model for each sample
'===========================================================

for !s = 1 to !n_samples_pi

  '-----------------------------------------------------------
  ' 7.3.1: Set sample selection
  '-----------------------------------------------------------
  
  if !s = 1 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !s = 2 then
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      if !s = 3 then
        smpl @all if year=2017 or year=2021
      endif
    endif
  endif

  '-----------------------------------------------------------
  ' 7.3.2: Create and estimate system
  '-----------------------------------------------------------
  %sys_name = system_name_pi(!s)
  system {%sys_name}

  {%sys_name}.append lhs_staples    = c(1)  + c(11)*logQ + c(21)*(w_staples    + c(11))*( ln_staples_p    - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.append lhs_meat       = c(2)  + c(12)*logQ + c(21)*(w_meat       + c(12))*( ln_meat_p       - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.append lhs_fish       = c(3)  + c(13)*logQ + c(21)*(w_fish       + c(13))*( ln_fish_p       - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.append lhs_milk       = c(4)  + c(14)*logQ + c(21)*(w_milk       + c(14))*( ln_milk_p       - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.append lhs_oils       = c(5)  + c(15)*logQ + c(21)*(w_oils       + c(15))*( ln_oils_p       - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.append lhs_fruits     = c(6)  + c(16)*logQ + c(21)*(w_fruits     + c(16))*( ln_fruits_p     - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.append lhs_vegetables = c(7)  + c(17)*logQ + c(21)*(w_vegetables + c(17))*( ln_vegetables_p - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.append lhs_other      = c(8)  + c(18)*logQ + c(21)*(w_other      + c(18))*( ln_other_p      - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.append lhs_sweets     = c(9)  + c(19)*logQ + c(21)*(w_sweets     + c(19))*( ln_sweets_p     - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.append lhs_beverages  = c(10) + c(20)*logQ + c(21)*(w_beverages  + c(20))*( ln_beverages_p  - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

  {%sys_name}.sur

  c(1)  = 0
  c(2)  = 0
  c(3)  = 0
  c(4)  = 0
  c(5)  = 0
  c(6)  = 0
  c(7)  = 0
  c(8)  = 0
  c(9)  = 0
  c(10) = 0

  c(11) = beta_staples
  c(12) = beta_meat
  c(13) = beta_fish
  c(14) = beta_milk
  c(15) = beta_oils
  c(16) = beta_fruits
  c(17) = beta_vegetables
  c(18) = beta_other
  c(19) = beta_sweets
  c(20) = beta_beverages

  c(21) = -0.5

  {%sys_name}.fiml


  '----------------------------
  ' 7.5 Bootstrap for PI Model
  '----------------------------
  ' WILD RESIDUAL BOOTSTRAP for PI Rotterdam Model - {%sample_label}
  ' Note: Only intercept and income coefficients recovered for alcohol (no price matrix)

  '============================================
  ' RECOVER 11th COMMODITY & BOOTSTRAP SEs
  ' Wild residual bootstrap with common multiplier v_t across equations
  '============================================

  ' 1. Baseline estimation
  {%sys_name}.fiml

  '-----------------------------------------------------------
  ' 2. Store baseline coefficients (including recovered 11th commodity)
  '-----------------------------------------------------------

  !ncoef_est = {%sys_name}.@ncoefs  ' Number of estimated coefficients (21)
  !ncoef_total = !ncoef_est + 2                 ' Add 11th commodity: 1 intercept + 1 income coefficient ONLY

  vector(!ncoef_total) b0

  ' Store estimated coefficients
  for !i = 1 to !ncoef_est
    b0(!i) = {%sys_name}.@coefs(!i)
  next

  ' Recover and store 11th commodity coefficients
  ' Position !ncoef_est+1: Intercept for Alcohol (alpha'_11)
  b0(!ncoef_est+1) = -(c(1) + c(2) + c(3) + c(4) + c(5) + c(6) + c(7) + c(8) + c(9) + c(10))

  ' Position !ncoef_est+2: Income coefficient (beta_11) for Alcohol
  b0(!ncoef_est+2) = -(c(11) + c(12) + c(13) + c(14) + c(15) + c(16) + c(17) + c(18) + c(19) + c(20))


  '-----------------------------------------------------------
  ' 3. Make residuals and fitted values for each equation
  '-----------------------------------------------------------
  {%sys_name}.makeresids res_staples res_meat res_fish res_milk res_oils res_fruits res_vegetables res_other res_sweets res_beverages

  series fit_staples    = lhs_staples    - res_staples
  series fit_meat       = lhs_meat       - res_meat
  series fit_fish       = lhs_fish       - res_fish
  series fit_milk       = lhs_milk       - res_milk
  series fit_oils       = lhs_oils       - res_oils
  series fit_fruits     = lhs_fruits     - res_fruits
  series fit_vegetables = lhs_vegetables - res_vegetables
  series fit_other      = lhs_other      - res_other
  series fit_sweets     = lhs_sweets     - res_sweets
  series fit_beverages  = lhs_beverages  - res_beverages

  ' Backup original LHS
  series lhs_staples_orig    = lhs_staples
  series lhs_meat_orig       = lhs_meat
  series lhs_fish_orig       = lhs_fish
  series lhs_milk_orig       = lhs_milk
  series lhs_oils_orig       = lhs_oils
  series lhs_fruits_orig     = lhs_fruits
  series lhs_vegetables_orig = lhs_vegetables
  series lhs_other_orig      = lhs_other
  series lhs_sweets_orig     = lhs_sweets
  series lhs_beverages_orig  = lhs_beverages


  '-----------------------------------------------------------
  ' 4. Bootstrap loop
  '-----------------------------------------------------------
  '!nboot = 4
  matrix(!nboot, !ncoef_total) boot_coefs

  for !r = 1 to !nboot

    ' Wild-bootstrap multiplier v_t ~ Rademacher(1)
    series wild = 2*(rnd>0.5) - 1

    ' Construct bootstrap LHS for each equation
    series lhs_staples    = fit_staples    + res_staples*wild
    series lhs_meat       = fit_meat       + res_meat*wild
    series lhs_fish       = fit_fish       + res_fish*wild
    series lhs_milk       = fit_milk       + res_milk*wild
    series lhs_oils       = fit_oils       + res_oils*wild
    series lhs_fruits     = fit_fruits     + res_fruits*wild
    series lhs_vegetables = fit_vegetables + res_vegetables*wild
    series lhs_other      = fit_other      + res_other*wild
    series lhs_sweets     = fit_sweets     + res_sweets*wild
    series lhs_beverages  = fit_beverages  + res_beverages*wild

    ' Re-estimate system on bootstrap sample
    {%sys_name}.fiml

    ' Store estimated coefficients
    for !k = 1 to !ncoef_est
      boot_coefs(!r, !k) = {%sys_name}.@coefs(!k)
      next

    ' Recover and store 11th commodity coefficients for this bootstrap iteration
    ' Intercept for Alcohol (alpha'_11)
    boot_coefs(!r, !ncoef_est+1) = -(c(1) + c(2) + c(3) + c(4) + c(5) + c(6) + c(7) + c(8) + c(9) + c(10))

    ' Income coefficient (beta_11) for Alcohol
    boot_coefs(!r, !ncoef_est+2) = -(c(11) + c(12) + c(13) + c(14) + c(15) + c(16) + c(17) + c(18) + c(19) + c(20))

  next  ' End bootstrap loop


  '-----------------------------------------------------------
  ' 5. Compute bootstrap means and standard errors
  '-----------------------------------------------------------
  vector(!ncoef_total) boot_mean = @cmean(boot_coefs)
  vector(!ncoef_total) boot_se = @cstdev(boot_coefs)

  ' Put results into coefficient vectors with sample-specific suffix
  %coef_suff = coef_suffix_pi(!s)
  coef(!ncoef_total) boot_mean_coef_PI_{%coef_suff}
    coef(!ncoef_total) boot_se_coef_PI_{%coef_suff}
  boot_mean_coef_PI_{%coef_suff} = boot_mean
  boot_se_coef_PI_{%coef_suff} = boot_se


  '-----------------------------------------------------------
  ' 6. Calculate t-statistics and p-values for all coefficients
  '-----------------------------------------------------------
  scalar df_pi = {%sys_name}.@regobs - !ncoef_est
  vector(!ncoef_total) boot_tstat
  vector(!ncoef_total) boot_pval

  for !k = 1 to !ncoef_total
    boot_tstat(!k) = b0(!k) / boot_se(!k)
    boot_pval(!k) = 2*(1 - @ctdist(@abs(boot_tstat(!k)), df_pi))
  next

  coef(!ncoef_total) boot_tstat_coef_PI_{%coef_suff}
  coef(!ncoef_total) boot_pval_coef_PI_{%coef_suff}
  boot_tstat_coef_PI_{%coef_suff} = boot_tstat
  boot_pval_coef_PI_{%coef_suff} = boot_pval


  '-----------------------------------------------------------
  ' 7. Create comprehensive table for Alcohol (11th commodity) coefficients
  '-----------------------------------------------------------
  %tbl_name = table_name_pi(!s)
  table {%tbl_name}
  {%tbl_name}(1,1) = "Alcohol (11th commodity) - RECOVERED Coefficients (PI Model) - " + %sample_label
  {%tbl_name}(2,1) = "Parameter"
  {%tbl_name}(2,2) = "Coefficient"
  {%tbl_name}(2,3) = "Boot SE"
  {%tbl_name}(2,4) = "t-Statistic"
  {%tbl_name}(2,5) = "Prob"

  !row = 3

  ' Intercept (alpha'_11)
  {%tbl_name}(!row, 1) = "Intercept (alpha'_11)"
  {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+1))
  {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+1))
  {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+1))
  {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+1))
  !row = !row + 1

  ' Income coefficient (beta_11)
  {%tbl_name}(!row, 1) = "Income (beta_11)"
  {%tbl_name}(!row, 2) = @str(b0(!ncoef_est+2))
  {%tbl_name}(!row, 3) = @str(boot_se(!ncoef_est+2))
  {%tbl_name}(!row, 4) = @str(boot_tstat(!ncoef_est+2))
  {%tbl_name}(!row, 5) = @str(boot_pval(!ncoef_est+2))

  'show {%tbl_name}


  '-----------------------------------------------------------
  ' 8. Restore baseline setup
  '-----------------------------------------------------------
  ' Restore original LHS series
  series lhs_staples    = lhs_staples_orig
  series lhs_meat       = lhs_meat_orig
  series lhs_fish       = lhs_fish_orig
  series lhs_milk       = lhs_milk_orig
  series lhs_oils       = lhs_oils_orig
  series lhs_fruits     = lhs_fruits_orig
  series lhs_vegetables = lhs_vegetables_orig
  series lhs_other      = lhs_other_orig
  series lhs_sweets     = lhs_sweets_orig
  series lhs_beverages  = lhs_beverages_orig

  {%sys_name}.sur
  {%sys_name}.fiml
next  ' End sample loop

' Restore full sample
smpl @all if year=2017 or year=2021



' Display summary message
'@uiprompt("Bootstrap complete! Check table: alcohol_coefs_Rot_PI_beta_endog_pool")


'----------------------------
' 7.6 No-Price Effect Rotterdam Model
'----------------------------
' EXTREME RESTRICTION: pi_ij = 0 for all i,j
' This tests whether price effects can be ignored entirely
'
' Specification: w_i(ln q_i - ln Q) = alpha_i + beta_i*logQ + e_i
'
' Economic interpretation:
'   - Demand responds only to income changes
'   - No substitution effects from relative price changes
'   - Nested within all other models
'
' Coefficient numbering:
'   Intercepts: c(1) to c(10)   - alpha_1 to alpha_10
'   Income:     c(11) to c(20)  - beta_1 to beta_10
'   Prices:     None (all set to zero)
'
' Starting values initialized from Engel curve estimates

' Loop setup: 3 sample categories
!n_samples_noprice = 3
svector(3) system_name_noprice
svector(3) table_name_noprice
svector(3) sample_label_noprice

system_name_noprice(1) = "Rot_No_price_low_exp"
system_name_noprice(2) = "Rot_No_price_high_exp"
system_name_noprice(3) = "Rot_No_price_pooled"

table_name_noprice(1) = "table_noprice_alcohol_coefs_low_exp"
table_name_noprice(2) = "table_noprice_alcohol_coefs_high_exp"
table_name_noprice(3) = "table_noprice_alcohol_coefs_pooled"

sample_label_noprice(1) = "Low Expenditure (Q1 & Q2)"
sample_label_noprice(2) = "High Expenditure (Q3 & Q4)"
sample_label_noprice(3) = "Pooled (All 2017 & 2021)"

' Define coefficient suffix for bootstrap SE variable naming
svector(3) coef_suffix_noprice
coef_suffix_noprice(1) = "low_exp"
coef_suffix_noprice(2) = "high_exp"
coef_suffix_noprice(3) = "pooled"

for !s = 1 to !n_samples_noprice

  ' Sample selection
  if !s = 1 then
    ' Low expenditure: Q1 & Q2
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !s = 2 then
      ' High expenditure: Q3 & Q4
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      ' Pooled: all data
      smpl @all if year=2017 or year=2021
    endif
  endif

  %sys_name = system_name_noprice(!s)
  %sample_label = sample_label_noprice(!s)

  '===========================================================
  ' NO-PRICE EFFECT ROTTERDAM MODEL - {%sample_label}
  ' System name: {%sys_name}
  ' Specification: w_i*(ln q_i - ln Q) = alpha_i + beta_i*logQ
  '===========================================================

  system {%sys_name}

  {%sys_name}.append lhs_staples    = c(1)  + c(11)*logQ
  {%sys_name}.append lhs_meat       = c(2)  + c(12)*logQ
  {%sys_name}.append lhs_fish       = c(3)  + c(13)*logQ
  {%sys_name}.append lhs_milk       = c(4)  + c(14)*logQ
  {%sys_name}.append lhs_oils       = c(5)  + c(15)*logQ
  {%sys_name}.append lhs_fruits     = c(6)  + c(16)*logQ
  {%sys_name}.append lhs_vegetables = c(7)  + c(17)*logQ
  {%sys_name}.append lhs_other      = c(8)  + c(18)*logQ
  {%sys_name}.append lhs_sweets     = c(9)  + c(19)*logQ
  {%sys_name}.append lhs_beverages  = c(10) + c(20)*logQ

  c(1)  = 0
  c(2)  = 0
  c(3)  = 0
  c(4)  = 0
  c(5)  = 0
  c(6)  = 0
  c(7)  = 0
  c(8)  = 0
  c(9)  = 0
  c(10) = 0

  c(11) = beta_staples
  c(12) = beta_meat
  c(13) = beta_fish
  c(14) = beta_milk
  c(15) = beta_oils
  c(16) = beta_fruits
  c(17) = beta_vegetables
  c(18) = beta_other
  c(19) = beta_sweets
  c(20) = beta_beverages

  {%sys_name}.fiml



  '----------------------------
  ' 7.7 Bootstrap for No-Price Effect Model
  '----------------------------
  ' WILD RESIDUAL BOOTSTRAP for No-Price Effect Rotterdam Model - {%sample_label}
  ' Only intercept and income coefficients recovered for alcohol

  '============================================
  ' RECOVER 11th COMMODITY & BOOTSTRAP SEs
  ' Wild residual bootstrap with common multiplier v_t across equations
  '============================================

  ' 1. Baseline estimation
  '{%sys_name}.fiml

  '-----------------------------------------------------------
  ' 2. Store baseline coefficients (including recovered 11th commodity)
  '-----------------------------------------------------------

  !ncoef_est_noprice = {%sys_name}.@ncoefs       ' Number of estimated coefficients (20)
  !ncoef_total_noprice = !ncoef_est_noprice + 2   ' Add 11th commodity: 1 intercept + 1 income coefficient

    vector(!ncoef_total_noprice) b0_noprice

  ' Store estimated coefficients
  for !i = 1 to !ncoef_est_noprice
    b0_noprice(!i) = {%sys_name}.@coefs(!i)
  next

  ' Recover and store 11th commodity coefficients
  ' Position !ncoef_est_noprice+1: Intercept for Alcohol (alpha_11)
  b0_noprice(!ncoef_est_noprice+1) = -(c(1) + c(2) + c(3) + c(4) + c(5) + c(6) + c(7) + c(8) + c(9) + c(10))

  ' Position !ncoef_est_noprice+2: Income coefficient (beta_11) for Alcohol
  b0_noprice(!ncoef_est_noprice+2) = -(c(11) + c(12) + c(13) + c(14) + c(15) + c(16) + c(17) + c(18) + c(19) + c(20))


  '-----------------------------------------------------------
  ' 3. Make residuals and fitted values for each equation
  '-----------------------------------------------------------
  {%sys_name}.makeresids res_staples_np res_meat_np res_fish_np res_milk_np res_oils_np res_fruits_np res_vegetables_np res_other_np res_sweets_np res_beverages_np

  series fit_staples_np    = lhs_staples    - res_staples_np
  series fit_meat_np       = lhs_meat       - res_meat_np
  series fit_fish_np       = lhs_fish       - res_fish_np
  series fit_milk_np       = lhs_milk       - res_milk_np
  series fit_oils_np       = lhs_oils       - res_oils_np
  series fit_fruits_np     = lhs_fruits     - res_fruits_np
  series fit_vegetables_np = lhs_vegetables - res_vegetables_np
  series fit_other_np      = lhs_other      - res_other_np
  series fit_sweets_np     = lhs_sweets     - res_sweets_np
  series fit_beverages_np  = lhs_beverages  - res_beverages_np

  ' Backup original LHS (if not already backed up)
  series lhs_staples_orig_np    = lhs_staples
  series lhs_staples_orig_np    = lhs_staples
  series lhs_meat_orig_np       = lhs_meat
  series lhs_fish_orig_np       = lhs_fish
  series lhs_milk_orig_np       = lhs_milk
  series lhs_oils_orig_np       = lhs_oils
  series lhs_fruits_orig_np     = lhs_fruits
  series lhs_vegetables_orig_np = lhs_vegetables
  series lhs_other_orig_np      = lhs_other
  series lhs_sweets_orig_np     = lhs_sweets
  series lhs_beverages_orig_np  = lhs_beverages


  '-----------------------------------------------------------
  ' 4. Bootstrap loop
  '-----------------------------------------------------------
  matrix(!nboot, !ncoef_total_noprice) boot_coefs_noprice

  for !r = 1 to !nboot

    ' Wild-bootstrap multiplier v_t ~ Rademacher(1)
    series wild_np = 2*(rnd>0.5) - 1

    ' Construct bootstrap LHS for each equation
    series lhs_staples    = fit_staples_np    + res_staples_np*wild_np
    series lhs_meat       = fit_meat_np       + res_meat_np*wild_np
    series lhs_fish       = fit_fish_np       + res_fish_np*wild_np
    series lhs_milk       = fit_milk_np       + res_milk_np*wild_np
    series lhs_oils       = fit_oils_np       + res_oils_np*wild_np
    series lhs_fruits     = fit_fruits_np     + res_fruits_np*wild_np
    series lhs_vegetables = fit_vegetables_np + res_vegetables_np*wild_np
    series lhs_other      = fit_other_np      + res_other_np*wild_np
    series lhs_sweets     = fit_sweets_np     + res_sweets_np*wild_np
    series lhs_beverages  = fit_beverages_np  + res_beverages_np*wild_np

    ' Re-estimate system on bootstrap sample
    {%sys_name}.fiml

    ' Store estimated coefficients
    for !k = 1 to !ncoef_est_noprice
      boot_coefs_noprice(!r, !k) = {%sys_name}.@coefs(!k)
      next

    ' Recover and store 11th commodity coefficients for this bootstrap iteration
    ' Intercept for Alcohol (alpha_11)
    boot_coefs_noprice(!r, !ncoef_est_noprice+1) = -(c(1) + c(2) + c(3) + c(4) + c(5) + c(6) + c(7) + c(8) + c(9) + c(10))

    ' Income coefficient (beta_11) for Alcohol
    boot_coefs_noprice(!r, !ncoef_est_noprice+2) = -(c(11) + c(12) + c(13) + c(14) + c(15) + c(16) + c(17) + c(18) + c(19) + c(20))

  next  ' End bootstrap loop


  '-----------------------------------------------------------
  ' 5. Compute bootstrap means and standard errors
  '-----------------------------------------------------------
  vector(!ncoef_total_noprice) boot_mean_noprice = @cmean(boot_coefs_noprice)
  vector(!ncoef_total_noprice) boot_se_noprice = @cstdev(boot_coefs_noprice)

  ' Put results into coefficient vectors with sample-specific suffix
  %coef_suff = coef_suffix_noprice(!s)
  coef(!ncoef_total_noprice) boot_mean_coef_noprice_{%coef_suff}
  coef(!ncoef_total_noprice) boot_se_coef_noprice_{%coef_suff}
  boot_mean_coef_noprice_{%coef_suff} = boot_mean_noprice
  boot_se_coef_noprice_{%coef_suff} = boot_se_noprice


  '-----------------------------------------------------------
  ' 6. Calculate t-statistics and p-values for all coefficients
  '-----------------------------------------------------------
  scalar df_noprice = {%sys_name}.@regobs - !ncoef_est_noprice
  vector(!ncoef_total_noprice) boot_tstat_noprice
  vector(!ncoef_total_noprice) boot_pval_noprice

  for !k = 1 to !ncoef_total_noprice
    boot_tstat_noprice(!k) = b0_noprice(!k) / boot_se_noprice(!k)
    boot_pval_noprice(!k) = 2*(1 - @ctdist(@abs(boot_tstat_noprice(!k)), df_noprice))
  next

  coef(!ncoef_total_noprice) boot_tstat_coef_noprice_{%coef_suff}
  coef(!ncoef_total_noprice) boot_pval_coef_noprice_{%coef_suff}
  boot_tstat_coef_noprice_{%coef_suff} = boot_tstat_noprice
  boot_pval_coef_noprice_{%coef_suff} = boot_pval_noprice


  '-----------------------------------------------------------
  ' 7. Create comprehensive table for Alcohol (11th commodity) coefficients
  '-----------------------------------------------------------
  %tbl_name = table_name_noprice(!s)
  table {%tbl_name}

  {%tbl_name}(1,1) = "Alcohol (11th commodity) - RECOVERED Coefficients (No-Price Model) - " + %sample_label
    {%tbl_name}(1,1) = "Alcohol (11th commodity) - RECOVERED Coefficients (No-Price Model) - " + %sample_label
  {%tbl_name}(2,1) = "Parameter"
  {%tbl_name}(2,2) = "Coefficient"
  {%tbl_name}(2,3) = "Boot SE"
  {%tbl_name}(2,4) = "t-Statistic"
  {%tbl_name}(2,5) = "Prob"

  !row = 3

  ' Intercept (alpha_11)
  {%tbl_name}(!row, 1) = "Intercept (alpha_11)"
  {%tbl_name}(!row, 2) = @str(b0_noprice(!ncoef_est_noprice+1))
  {%tbl_name}(!row, 3) = @str(boot_se_noprice(!ncoef_est_noprice+1))
  {%tbl_name}(!row, 4) = @str(boot_tstat_noprice(!ncoef_est_noprice+1))
  {%tbl_name}(!row, 5) = @str(boot_pval_noprice(!ncoef_est_noprice+1))
  !row = !row + 1

  ' Income coefficient (beta_11)
  {%tbl_name}(!row, 1) = "Income (beta_11)"
  {%tbl_name}(!row, 2) = @str(b0_noprice(!ncoef_est_noprice+2))
  {%tbl_name}(!row, 3) = @str(boot_se_noprice(!ncoef_est_noprice+2))
  {%tbl_name}(!row, 4) = @str(boot_tstat_noprice(!ncoef_est_noprice+2))
  {%tbl_name}(!row, 5) = @str(boot_pval_noprice(!ncoef_est_noprice+2))

  'show {%tbl_name}

  'reset no-price estimation after bootstrap'
  c(1)  = 0
  c(2)  = 0
  c(3)  = 0
  c(4)  = 0
  c(5)  = 0
  c(6)  = 0
  c(7)  = 0
  c(8)  = 0
  c(9)  = 0
  c(10) = 0

  c(11) = beta_staples
  c(12) = beta_meat
  c(13) = beta_fish
  c(14) = beta_milk
  c(15) = beta_oils
  c(16) = beta_fruits
  c(17) = beta_vegetables
  c(18) = beta_other
  c(19) = beta_sweets
  c(20) = beta_beverages

  {%sys_name}.fiml
  '-----------------------------------------------------------
  ' 8. Restore baseline setup
  '-----------------------------------------------------------
  ' Restore original LHS series
  series lhs_staples    = lhs_staples_orig_np
  series lhs_meat       = lhs_meat_orig_np
  series lhs_fish       = lhs_fish_orig_np
  series lhs_milk       = lhs_milk_orig_np
  series lhs_oils       = lhs_oils_orig_np
  series lhs_fruits     = lhs_fruits_orig_np
  series lhs_vegetables = lhs_vegetables_orig_np
  series lhs_other      = lhs_other_orig_np
  series lhs_sweets     = lhs_sweets_orig_np
  series lhs_beverages  = lhs_beverages_orig_np

  {%sys_name}.sur
  {%sys_name}.fiml
next  ' End sample loop

' Restore full sample
smpl @all if year=2017 or year=2021

' Display summary message
'@uiprompt("No-Price Model Bootstrap complete! Check table: table_noprice_alcohol_coefs")



'===========================================================
' SECTION 8: MODEL COMPARISON - LIKELIHOOD RATIO TESTS
'===========================================================
' Compare nested Rotterdam models using likelihood ratio tests
'
' Model hierarchy (from least to most restrictive):
'   0. Unrestricted Relative (UR): no restrictions on prices (all 11 prices free)
'   1. Homogeneity (H): SUM_j pi_ij = 0
'   2. Symmetry (S): pi_ij = pi_ji + homogeneity
'   3. Preference Independence (PI): pi_ij = phi*theta_i*theta_j + symmetry + homogeneity
'   4. No-Price Effect (NP): pi_ij = 0 + all above
'
' LR test statistic: -2  x  log(L_restricted / L_unrestricted)
' Under H0 (restrictions valid): LR ~ χ²(df) where df = difference in # of parameters
'
' Test sequence:
'   - UR vs H: Tests homogeneity restriction (10 d.f.)
'   - UR vs S, UR vs PI, UR vs NP: Alternative comparisons from unrestricted
'   - H vs S: Tests symmetry restriction
'   - S vs PI: Tests preference independence
'   - PI vs NP: Tests existence of any price effects
'   - H vs PI, H vs NP, S vs NP: Alternative comparisons
'
' IMPORTANT: Always run SUR/LS before FIML to reset starting values
' Reason: System objects retain coefficient values from previous estimations
' which can contaminate FIML optimization if not reset
' For restricted models: use .sur then .fiml
' For unrestricted relative: use .ls then .fiml (faster warm-start)

'*******************************************************************************************************
'-----------------------------------------------------------
' 8.1: Re-estimate all models using FIML
'-----------------------------------------------------------

' Model 0: Unrestricted Relative - FIML (10 equations, alcohol recovered)
' All 11 prices free per equation, no homogeneity restriction
' Coefficient indexing:
'   Intercepts: c(i)       for i=1..10
'   Income:     c(10+i)    for i=1..10
'   Prices:     c(100 + 11*(i-1) + j)  for equation i=1..10, price j=1..11
' Alcohol recovery: adding-up constraints (alpha_11 = -SUM alpha_i, etc.)

delete(noerr) Unrest_Rel_FIML_pooled
system Unrest_Rel_FIML_pooled

' LHS variable names (10 estimated equations, alcohol omitted then recovered)
svector(10) ur_lhs_names
ur_lhs_names(1)  = "lhs_staples"
ur_lhs_names(2)  = "lhs_meat"
ur_lhs_names(3)  = "lhs_fish"
ur_lhs_names(4)  = "lhs_milk"
ur_lhs_names(5)  = "lhs_oils"
ur_lhs_names(6)  = "lhs_fruits"
ur_lhs_names(7)  = "lhs_vegetables"
ur_lhs_names(8)  = "lhs_other"
ur_lhs_names(9)  = "lhs_sweets"
ur_lhs_names(10) = "lhs_beverages"

' Log price variable names (all 11 goods)
svector(11) ur_ln_price_names
ur_ln_price_names(1)  = "ln_staples_p"
ur_ln_price_names(2)  = "ln_meat_p"
ur_ln_price_names(3)  = "ln_fish_p"
ur_ln_price_names(4)  = "ln_milk_p"
ur_ln_price_names(5)  = "ln_oils_p"
ur_ln_price_names(6)  = "ln_fruits_p"
ur_ln_price_names(7)  = "ln_vegetables_p"
ur_ln_price_names(8)  = "ln_other_p"
ur_ln_price_names(9)  = "ln_sweets_p"
ur_ln_price_names(10) = "ln_beverages_p"
ur_ln_price_names(11) = "ln_alcohol_p"

' Build and append 10 system equations programmatically
for !i = 1 to 10
  %eq = ur_lhs_names(!i) + " = c(" + @str(!i) + ") + c(" + @str(10+!i) + ")*logQ"
  for !j = 1 to 11
    !pidx = 100 + 11*(!i-1) + !j
    %eq = %eq + " + c(" + @str(!pidx) + ")*" + ur_ln_price_names(!j)
  next
  Unrest_Rel_FIML_pooled.append {%eq}
next

' Estimate: LS warm-start then FIML
Unrest_Rel_FIML_pooled.ls
Unrest_Rel_FIML_pooled.fiml
scalar logL_unrest = Unrest_Rel_FIML_pooled.@logl
scalar ncoef_unrest = Unrest_Rel_FIML_pooled.@ncoefs
scalar nprice_unrest = ncoef_unrest - 20

' Recover alcohol (11th good) via adding-up constraints
matrix(11, 13) coef_unrest_rel_pooled

for !i = 1 to 10
  coef_unrest_rel_pooled(!i, 1) = c(!i)
  coef_unrest_rel_pooled(!i, 2) = c(10+!i)
  for !j = 1 to 11
    coef_unrest_rel_pooled(!i, !j+2) = c(100 + 11*(!i-1) + !j)
  next
next

for !k = 1 to 13
  !sum_k = 0
  for !i = 1 to 10
    !sum_k = !sum_k + coef_unrest_rel_pooled(!i, !k)
  next
  coef_unrest_rel_pooled(11, !k) = -!sum_k
next

' Model 1: Homogeneity - Use FIML
' Reset starting values with SUR first
Rot_GLS_homog_pooled.sur
Rot_GLS_homog_pooled.fiml
scalar logL_homog = Rot_GLS_homog_pooled.@logl
scalar ncoef_homog = Rot_GLS_homog_pooled.@ncoefs
scalar nprice_homog = ncoef_homog - 20

' Model 2: Symmetry + Homogeneity - Use FIML
' Always run SUR before FIML to reset starting values
' Reason: FIML Starting Value Contamination
' - the system object retains coefficient values from the last random bootstrap iteration
' - subsequent FIML calls use contaminated starting values
Rot_GLS_symmetry_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.fiml
scalar logL_symm = Rot_GLS_symmetry_homog_pooled.@logl
scalar ncoef_symm = Rot_GLS_symmetry_homog_pooled.@ncoefs
scalar nprice_symm = ncoef_symm - 20

' Model 3: Preference Independence - FIML
' Reset starting values with SUR first
Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
scalar logL_pi = Rot_PI_beta_endog_pooled.@logl
scalar ncoef_pi = Rot_PI_beta_endog_pooled.@ncoefs
scalar nprice_pi = 1

' Model 4: No-Price Effect - FIML
' Reset starting values with SUR first
Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml
scalar logL_noprice = Rot_No_price_pooled.@logl
scalar ncoef_noprice = Rot_No_price_pooled.@ncoefs
scalar nprice_noprice = 0


'-----------------------------------------------------------
' 8.1.5: Verify log-likelihood values are valid
'-----------------------------------------------------------
'' Display log-likelihoods to verify they're not NA
'@uiprompt("Log-likelihood values: " _
'  + "Homogeneity=" + @str(logL_homog) + ", " _
'  + "Symmetry=" + @str(logL_symm) + ", " _
'  + "PI=" + @str(logL_pi) + ", " _
'  + "No-Price=" + @str(logL_noprice))


'-----------------------------------------------------------
' 8.2: Compute LR statistics and critical values
'-----------------------------------------------------------

' Row 0: Unrestricted Relative vs Others
' Unrestricted Relative vs Homogeneity
scalar LR_ur_h = 2 * (logL_unrest - logL_homog)
scalar df_ur_h = nprice_unrest - nprice_homog
scalar cv5_ur_h = @qchisq(0.95, df_ur_h)
scalar cv1_ur_h = @qchisq(0.99, df_ur_h)

' Unrestricted Relative vs Symmetry
scalar LR_ur_s = 2 * (logL_unrest - logL_symm)
scalar df_ur_s = nprice_unrest - nprice_symm
scalar cv5_ur_s = @qchisq(0.95, df_ur_s)
scalar cv1_ur_s = @qchisq(0.99, df_ur_s)

' Unrestricted Relative vs PI
scalar LR_ur_p = 2 * (logL_unrest - logL_pi)
scalar df_ur_p = nprice_unrest - nprice_pi
scalar cv5_ur_p = @qchisq(0.95, df_ur_p)
scalar cv1_ur_p = @qchisq(0.99, df_ur_p)

' Unrestricted Relative vs No-Price
scalar LR_ur_n = 2 * (logL_unrest - logL_noprice)
scalar df_ur_n = nprice_unrest - nprice_noprice
scalar cv5_ur_n = @qchisq(0.95, df_ur_n)
scalar cv1_ur_n = @qchisq(0.99, df_ur_n)

' Row 1: Homogeneity vs Others
' Homogeneity vs Symmetry
scalar LR_h_s = 2 * (logL_homog - logL_symm)
scalar df_h_s = nprice_homog - nprice_symm
scalar cv5_h_s = @qchisq(0.95, df_h_s)
scalar cv1_h_s = @qchisq(0.99, df_h_s)

' Homogeneity vs PI
scalar LR_h_p = 2 * (logL_homog - logL_pi)
scalar df_h_p = nprice_homog - nprice_pi
scalar cv5_h_p = @qchisq(0.95, df_h_p)
scalar cv1_h_p = @qchisq(0.99, df_h_p)

' Homogeneity vs No-Price
scalar LR_h_n = 2 * (logL_homog - logL_noprice)
scalar df_h_n = nprice_homog - nprice_noprice
scalar cv5_h_n = @qchisq(0.95, df_h_n)
scalar cv1_h_n = @qchisq(0.99, df_h_n)

' Row 2: Symmetry vs Others
' Symmetry vs PI
scalar LR_s_p = 2 * (logL_symm - logL_pi)
scalar df_s_p = nprice_symm - nprice_pi
scalar cv5_s_p = @qchisq(0.95, df_s_p)
scalar cv1_s_p = @qchisq(0.99, df_s_p)

' Symmetry vs No-Price
scalar LR_s_n = 2 * (logL_symm - logL_noprice)
scalar df_s_n = nprice_symm - nprice_noprice
scalar cv5_s_n = @qchisq(0.95, df_s_n)
scalar cv1_s_n = @qchisq(0.99, df_s_n)

' Row 3: PI vs No-Price
scalar LR_p_n = 2 * (logL_pi - logL_noprice)
scalar df_p_n = nprice_pi - nprice_noprice
scalar cv5_p_n = @qchisq(0.95, df_p_n)
scalar cv1_p_n = @qchisq(0.99, df_p_n)


'-----------------------------------------------------------
' 8.3: Create Section B Table
'-----------------------------------------------------------
table table_LR_models

' Title
table_LR_models(1,1) = "B. Likelihood-ratio statistic"
table_LR_models(2,1) = "(5% critical value; 1% critical value; d.f)"

' Column headers (6 columns: row label + 5 null models)
table_LR_models(3,1) = "Alternative Models"
table_LR_models(3,2) = "Homogeneity"
table_LR_models(3,3) = "Symmetry"
table_LR_models(3,4) = "Preference Independence"
table_LR_models(3,5) = "No-Price Effect"

!row = 4

'----------------------------
' Row 0: Unrestricted Relative (Alternative Model)
'----------------------------
table_LR_models(!row, 1) = "Unrestricted Relative"
table_LR_models(!row, 2) = @str(LR_ur_h, "f.2")
table_LR_models(!row, 3) = @str(LR_ur_s, "f.2")
table_LR_models(!row, 4) = @str(LR_ur_p, "f.2")
table_LR_models(!row, 5) = @str(LR_ur_n, "f.2")
!row = !row + 1

' Critical values for Unrestricted Relative
table_LR_models(!row, 1) = " "
table_LR_models(!row, 2) = "(" + @str(cv5_ur_h, "f.2") + "; " + @str(cv1_ur_h, "f.2") + "; " + @str(df_ur_h) + ")"
table_LR_models(!row, 3) = "(" + @str(cv5_ur_s, "f.2") + "; " + @str(cv1_ur_s, "f.2") + "; " + @str(df_ur_s) + ")"
table_LR_models(!row, 4) = "(" + @str(cv5_ur_p, "f.2") + "; " + @str(cv1_ur_p, "f.2") + "; " + @str(df_ur_p) + ")"
table_LR_models(!row, 5) = "(" + @str(cv5_ur_n, "f.2") + "; " + @str(cv1_ur_n, "f.2") + "; " + @str(df_ur_n) + ")"
!row = !row + 1

'----------------------------
' Row 1: Homogeneity (Alternative Model)
'----------------------------
table_LR_models(!row, 1) = "Homogeneity"
table_LR_models(!row, 2) = "-"
table_LR_models(!row, 3) = @str(LR_h_s, "f.2")
table_LR_models(!row, 4) = @str(LR_h_p, "f.2")
table_LR_models(!row, 5) = @str(LR_h_n, "f.2")
!row = !row + 1

' Critical values for Homogeneity
table_LR_models(!row, 1) = " "
table_LR_models(!row, 2) = " "
table_LR_models(!row, 3) = "(" + @str(cv5_h_s, "f.2") + "; " + @str(cv1_h_s, "f.2") + "; " + @str(df_h_s) + ")"
table_LR_models(!row, 4) = "(" + @str(cv5_h_p, "f.2") + "; " + @str(cv1_h_p, "f.2") + "; " + @str(df_h_p) + ")"
table_LR_models(!row, 5) = "(" + @str(cv5_h_n, "f.2") + "; " + @str(cv1_h_n, "f.2") + "; " + @str(df_h_n) + ")"
!row = !row + 1

'----------------------------
' Row 2: Symmetry (Alternative Model)
'----------------------------
table_LR_models(!row, 1) = "Symmetry"
table_LR_models(!row, 2) = "-"
table_LR_models(!row, 3) = "-"
table_LR_models(!row, 4) = @str(LR_s_p, "f.2")
table_LR_models(!row, 5) = @str(LR_s_n, "f.2")
!row = !row + 1

' Critical values for Symmetry
table_LR_models(!row, 1) = " "
table_LR_models(!row, 2) = " "
table_LR_models(!row, 3) = " "
table_LR_models(!row, 4) = "(" + @str(cv5_s_p, "f.2") + "; " + @str(cv1_s_p, "f.2") + "; " + @str(df_s_p) + ")"
table_LR_models(!row, 5) = "(" + @str(cv5_s_n, "f.2") + "; " + @str(cv1_s_n, "f.2") + "; " + @str(df_s_n) + ")"
!row = !row + 1

'----------------------------
' Row 3: Preference Independence (Alternative Model)
'----------------------------
table_LR_models(!row, 1) = "Preference Independence"
table_LR_models(!row, 2) = "-"
table_LR_models(!row, 3) = "-"
table_LR_models(!row, 4) = "-"
table_LR_models(!row, 5) = @str(LR_p_n, "f.2")
!row = !row + 1

' Critical values for PI
table_LR_models(!row, 1) = " "
table_LR_models(!row, 2) = " "
table_LR_models(!row, 3) = " "
table_LR_models(!row, 4) = " "
table_LR_models(!row, 5) = "(" + @str(cv5_p_n, "f.2") + "; " + @str(cv1_p_n, "f.2") + "; " + @str(df_p_n) + ")"
!row = !row + 1

' Blank row for spacing
!row = !row + 1

' Footnote
table_LR_models(!row, 1) = "Note: The likelihood-ratio test statistic is -2  x  log(L_r/L_u), where L_r and L_u denote the"
!row = !row + 1
table_LR_models(!row, 1) = "likelihood values corresponding to the restricted (null) and unrestricted (alternative) models,"
!row = !row + 1
table_LR_models(!row, 1) = "respectively. Under the null, this follows a chi-squared distribution with degrees of freedom equal to"
!row = !row + 1
table_LR_models(!row, 1) = "the difference in the number of free parameters (price parameters only)."

show table_LR_models

' Restore baseline estimates
Unrest_Rel_FIML_pooled.ls
Unrest_Rel_FIML_pooled.fiml
Rot_GLS_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.sur
Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml

'===========================================================
' SECTION 9: BOOTSTRAP LIKELIHOOD RATIO TESTS
' Use FIML consistently for both residuals AND estimation
' ALWAYS run SUR before FIML to prevent starting value contamination
'===========================================================

!nboot_lr = nboot_run  ' Default/previous run:300
!seed = 12345

' Backup original LHS
series lhs_staples_orig = lhs_staples
series lhs_meat_orig = lhs_meat
series lhs_fish_orig = lhs_fish
series lhs_milk_orig = lhs_milk
series lhs_oils_orig = lhs_oils
series lhs_fruits_orig = lhs_fruits
series lhs_vegetables_orig = lhs_vegetables
series lhs_other_orig = lhs_other
series lhs_sweets_orig = lhs_sweets
series lhs_beverages_orig = lhs_beverages


'===========================================================
' TEST 1: Homogeneity vs Symmetry
' Null: Symmetry, Alternative: Homogeneity
'===========================================================

' 9.1.1: Estimate null model with FIML (with SUR reset)
Rot_GLS_symmetry_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.fiml
Rot_GLS_symmetry_homog_pooled.makeresids res_s1 res_s2 res_s3 res_s4 res_s5 res_s6 res_s7 res_s8 res_s9 res_s10

series fit_s1 = lhs_staples - res_s1
series fit_s2 = lhs_meat - res_s2
series fit_s3 = lhs_fish - res_s3
series fit_s4 = lhs_milk - res_s4
series fit_s5 = lhs_oils - res_s5
series fit_s6 = lhs_fruits - res_s6
series fit_s7 = lhs_vegetables - res_s7
series fit_s8 = lhs_other - res_s8
series fit_s9 = lhs_sweets - res_s9
series fit_s10 = lhs_beverages - res_s10

' 9.1.2: Get observed LR using FIML with SUR reset
Rot_GLS_homog_pooled.sur
Rot_GLS_homog_pooled.fiml
scalar logL_homog_obs = Rot_GLS_homog_pooled.@logl

Rot_GLS_symmetry_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.fiml
scalar logL_symm_obs = Rot_GLS_symmetry_homog_pooled.@logl

scalar LR_obs_1 = 2 * (logL_homog_obs - logL_symm_obs)

' 9.1.3: Bootstrap loop
vector(!nboot_lr) LR_boot_1

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_s1 + res_s1*v
  series lhs_meat = fit_s2 + res_s2*v
  series lhs_fish = fit_s3 + res_s3*v
  series lhs_milk = fit_s4 + res_s4*v
  series lhs_oils = fit_s5 + res_s5*v
  series lhs_fruits = fit_s6 + res_s6*v
  series lhs_vegetables = fit_s7 + res_s7*v
  series lhs_other = fit_s8 + res_s8*v
  series lhs_sweets = fit_s9 + res_s9*v
  series lhs_beverages = fit_s10 + res_s10*v

  Rot_GLS_homog_pooled.sur(noprint)
  Rot_GLS_homog_pooled.fiml(noprint)
  scalar logL_homog_b = Rot_GLS_homog_pooled.@logl

  Rot_GLS_symmetry_homog_pooled.sur(noprint)
  Rot_GLS_symmetry_homog_pooled.fiml(noprint)
  scalar logL_symm_b = Rot_GLS_symmetry_homog_pooled.@logl

  LR_boot_1(!b) = 2 * (logL_homog_b - logL_symm_b)

next

' Compute p-value and critical values
scalar count_exceed_1 = 0
for !b = 1 to !nboot_lr
  if LR_boot_1(!b) >= LR_obs_1 then
    count_exceed_1 = count_exceed_1 + 1
  endif
next
scalar p_value_1 = count_exceed_1 / !nboot_lr

vector(!nboot_lr) LR_sorted_1 = @sort(LR_boot_1)
scalar cv90_boot_1 = LR_sorted_1(@round(0.90*!nboot_lr))
scalar cv95_boot_1 = LR_sorted_1(@round(0.95*!nboot_lr))
scalar cv99_boot_1 = LR_sorted_1(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' TEST 2: Homogeneity vs Preference Independence
' Null: PI, Alternative: Homogeneity
'===========================================================

' 9.2.1: Estimate null model (PI) with FIML (with SUR reset)
Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
Rot_PI_beta_endog_pooled.makeresids res_p1 res_p2 res_p3 res_p4 res_p5 res_p6 res_p7 res_p8 res_p9 res_p10

series fit_p1 = lhs_staples - res_p1
series fit_p2 = lhs_meat - res_p2
series fit_p3 = lhs_fish - res_p3
series fit_p4 = lhs_milk - res_p4
series fit_p5 = lhs_oils - res_p5
series fit_p6 = lhs_fruits - res_p6
series fit_p7 = lhs_vegetables - res_p7
series fit_p8 = lhs_other - res_p8
series fit_p9 = lhs_sweets - res_p9
series fit_p10 = lhs_beverages - res_p10

' 9.2.2: Get observed LR with SUR reset
Rot_GLS_homog_pooled.sur
Rot_GLS_homog_pooled.fiml
scalar logL_homog_obs = Rot_GLS_homog_pooled.@logl

Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
scalar logL_pi_obs = Rot_PI_beta_endog_pooled.@logl

scalar LR_obs_2 = 2 * (logL_homog_obs - logL_pi_obs)

' 9.2.3: Bootstrap loop
vector(!nboot_lr) LR_boot_2

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_p1 + res_p1*v
  series lhs_meat = fit_p2 + res_p2*v
  series lhs_fish = fit_p3 + res_p3*v
  series lhs_milk = fit_p4 + res_p4*v
  series lhs_oils = fit_p5 + res_p5*v
  series lhs_fruits = fit_p6 + res_p6*v
  series lhs_vegetables = fit_p7 + res_p7*v
  series lhs_other = fit_p8 + res_p8*v
  series lhs_sweets = fit_p9 + res_p9*v
  series lhs_beverages = fit_p10 + res_p10*v

  Rot_GLS_homog_pooled.sur(noprint)
  Rot_GLS_homog_pooled.fiml(noprint)
  scalar logL_homog_b = Rot_GLS_homog_pooled.@logl

  Rot_PI_beta_endog_pooled.sur(noprint)
  Rot_PI_beta_endog_pooled.fiml(noprint)
  scalar logL_pi_b = Rot_PI_beta_endog_pooled.@logl

  LR_boot_2(!b) = 2 * (logL_homog_b - logL_pi_b)

next

' Compute statistics
scalar count_exceed_2 = 0
for !b = 1 to !nboot_lr
  if LR_boot_2(!b) >= LR_obs_2 then
    count_exceed_2 = count_exceed_2 + 1
  endif
next
scalar p_value_2 = count_exceed_2 / !nboot_lr

vector(!nboot_lr) LR_sorted_2 = @sort(LR_boot_2)
scalar cv90_boot_2 = LR_sorted_2(@round(0.90*!nboot_lr))
scalar cv95_boot_2 = LR_sorted_2(@round(0.95*!nboot_lr))
scalar cv99_boot_2 = LR_sorted_2(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' TEST 3: Symmetry vs Preference Independence
' Null: PI, Alternative: Symmetry
'===========================================================

' 9.3.1: Get observed LR with SUR reset (residuals already from PI model above)
Rot_GLS_symmetry_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.fiml
scalar logL_symm_obs = Rot_GLS_symmetry_homog_pooled.@logl

Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
scalar logL_pi_obs = Rot_PI_beta_endog_pooled.@logl

scalar LR_obs_3 = 2 * (logL_symm_obs - logL_pi_obs)

' 9.3.2: Bootstrap loop (using PI residuals from TEST 2)
vector(!nboot_lr) LR_boot_3

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_p1 + res_p1*v
  series lhs_meat = fit_p2 + res_p2*v
  series lhs_fish = fit_p3 + res_p3*v
  series lhs_milk = fit_p4 + res_p4*v
  series lhs_oils = fit_p5 + res_p5*v
  series lhs_fruits = fit_p6 + res_p6*v
  series lhs_vegetables = fit_p7 + res_p7*v
  series lhs_other = fit_p8 + res_p8*v
  series lhs_sweets = fit_p9 + res_p9*v
  series lhs_beverages = fit_p10 + res_p10*v

  Rot_GLS_symmetry_homog_pooled.sur(noprint)
  Rot_GLS_symmetry_homog_pooled.fiml(noprint)
  scalar logL_symm_b = Rot_GLS_symmetry_homog_pooled.@logl

  Rot_PI_beta_endog_pooled.sur(noprint)
  Rot_PI_beta_endog_pooled.fiml(noprint)
  scalar logL_pi_b = Rot_PI_beta_endog_pooled.@logl

  LR_boot_3(!b) = 2 * (logL_symm_b - logL_pi_b)

next

' Compute statistics
scalar count_exceed_3 = 0
for !b = 1 to !nboot_lr
  if LR_boot_3(!b) >= LR_obs_3 then
    count_exceed_3 = count_exceed_3 + 1
  endif
next
scalar p_value_3 = count_exceed_3 / !nboot_lr

vector(!nboot_lr) LR_sorted_3 = @sort(LR_boot_3)
scalar cv90_boot_3 = LR_sorted_3(@round(0.90*!nboot_lr))
scalar cv95_boot_3 = LR_sorted_3(@round(0.95*!nboot_lr))
scalar cv99_boot_3 = LR_sorted_3(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' TEST 4: Homogeneity vs No-Price Effect
' Null: No-Price, Alternative: Homogeneity
'===========================================================

' 9.4.1: Estimate null model (No-Price) with FIML (with SUR reset)
Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml
Rot_No_price_pooled.makeresids res_n1 res_n2 res_n3 res_n4 res_n5 res_n6 res_n7 res_n8 res_n9 res_n10

series fit_n1 = lhs_staples - res_n1
series fit_n2 = lhs_meat - res_n2
series fit_n3 = lhs_fish - res_n3
series fit_n4 = lhs_milk - res_n4
series fit_n5 = lhs_oils - res_n5
series fit_n6 = lhs_fruits - res_n6
series fit_n7 = lhs_vegetables - res_n7
series fit_n8 = lhs_other - res_n8
series fit_n9 = lhs_sweets - res_n9
series fit_n10 = lhs_beverages - res_n10

' 9.4.2: Get observed LR with SUR reset
Rot_GLS_homog_pooled.sur
Rot_GLS_homog_pooled.fiml
scalar logL_homog_obs = Rot_GLS_homog_pooled.@logl

Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml
scalar logL_noprice_obs = Rot_No_price_pooled.@logl

scalar LR_obs_4 = 2 * (logL_homog_obs - logL_noprice_obs)

' 9.4.3: Bootstrap loop
vector(!nboot_lr) LR_boot_4

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_n1 + res_n1*v
  series lhs_meat = fit_n2 + res_n2*v
  series lhs_fish = fit_n3 + res_n3*v
  series lhs_milk = fit_n4 + res_n4*v
  series lhs_oils = fit_n5 + res_n5*v
  series lhs_fruits = fit_n6 + res_n6*v
  series lhs_vegetables = fit_n7 + res_n7*v
  series lhs_other = fit_n8 + res_n8*v
  series lhs_sweets = fit_n9 + res_n9*v
  series lhs_beverages = fit_n10 + res_n10*v

  Rot_GLS_homog_pooled.sur(noprint)
  Rot_GLS_homog_pooled.fiml(noprint)
  scalar logL_homog_b = Rot_GLS_homog_pooled.@logl

  Rot_No_price_pooled.sur(noprint)
  Rot_No_price_pooled.fiml(noprint)
  scalar logL_noprice_b = Rot_No_price_pooled.@logl

  LR_boot_4(!b) = 2 * (logL_homog_b - logL_noprice_b)

next

' Compute statistics
scalar count_exceed_4 = 0
for !b = 1 to !nboot_lr
  if LR_boot_4(!b) >= LR_obs_4 then
    count_exceed_4 = count_exceed_4 + 1
  endif
next
scalar p_value_4 = count_exceed_4 / !nboot_lr

vector(!nboot_lr) LR_sorted_4 = @sort(LR_boot_4)
scalar cv90_boot_4 = LR_sorted_4(@round(0.90*!nboot_lr))
scalar cv95_boot_4 = LR_sorted_4(@round(0.95*!nboot_lr))
scalar cv99_boot_4 = LR_sorted_4(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' TEST 5: Symmetry vs No-Price Effect
' Null: No-Price, Alternative: Symmetry
'===========================================================

' 9.5.1: Get observed LR with SUR reset (residuals already from No-Price above)
Rot_GLS_symmetry_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.fiml
scalar logL_symm_obs = Rot_GLS_symmetry_homog_pooled.@logl

Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml
scalar logL_noprice_obs = Rot_No_price_pooled.@logl

scalar LR_obs_5 = 2 * (logL_symm_obs - logL_noprice_obs)

' 9.5.2: Bootstrap loop (using No-Price residuals from TEST 4)
vector(!nboot_lr) LR_boot_5

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_n1 + res_n1*v
  series lhs_meat = fit_n2 + res_n2*v
  series lhs_fish = fit_n3 + res_n3*v
  series lhs_milk = fit_n4 + res_n4*v
  series lhs_oils = fit_n5 + res_n5*v
  series lhs_fruits = fit_n6 + res_n6*v
  series lhs_vegetables = fit_n7 + res_n7*v
  series lhs_other = fit_n8 + res_n8*v
  series lhs_sweets = fit_n9 + res_n9*v
  series lhs_beverages = fit_n10 + res_n10*v

  Rot_GLS_symmetry_homog_pooled.sur(noprint)
  Rot_GLS_symmetry_homog_pooled.fiml(noprint)
  scalar logL_symm_b = Rot_GLS_symmetry_homog_pooled.@logl

  Rot_No_price_pooled.sur(noprint)
  Rot_No_price_pooled.fiml(noprint)
  scalar logL_noprice_b = Rot_No_price_pooled.@logl

  LR_boot_5(!b) = 2 * (logL_symm_b - logL_noprice_b)

next

' Compute statistics
scalar count_exceed_5 = 0
for !b = 1 to !nboot_lr
  if LR_boot_5(!b) >= LR_obs_5 then
    count_exceed_5 = count_exceed_5 + 1
  endif
next
scalar p_value_5 = count_exceed_5 / !nboot_lr

vector(!nboot_lr) LR_sorted_5 = @sort(LR_boot_5)
scalar cv90_boot_5 = LR_sorted_5(@round(0.90*!nboot_lr))
scalar cv95_boot_5 = LR_sorted_5(@round(0.95*!nboot_lr))
scalar cv99_boot_5 = LR_sorted_5(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' TEST 6: PI vs No-Price Effect
' Null: No-Price, Alternative: PI
'===========================================================

' 9.6.1: Get observed LR with SUR reset (residuals already from No-Price above)
Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
scalar logL_pi_obs = Rot_PI_beta_endog_pooled.@logl

Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml
scalar logL_noprice_obs = Rot_No_price_pooled.@logl

scalar LR_obs_6 = 2 * (logL_pi_obs - logL_noprice_obs)

' 9.6.2: Bootstrap loop (using No-Price residuals from TEST 4)
vector(!nboot_lr) LR_boot_6

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_n1 + res_n1*v
  series lhs_meat = fit_n2 + res_n2*v
  series lhs_fish = fit_n3 + res_n3*v
  series lhs_milk = fit_n4 + res_n4*v
  series lhs_oils = fit_n5 + res_n5*v
  series lhs_fruits = fit_n6 + res_n6*v
  series lhs_vegetables = fit_n7 + res_n7*v
  series lhs_other = fit_n8 + res_n8*v
  series lhs_sweets = fit_n9 + res_n9*v
  series lhs_beverages = fit_n10 + res_n10*v

  Rot_PI_beta_endog_pooled.sur(noprint)
  Rot_PI_beta_endog_pooled.fiml(noprint)
  scalar logL_pi_b = Rot_PI_beta_endog_pooled.@logl

  Rot_No_price_pooled.sur(noprint)
  Rot_No_price_pooled.fiml(noprint)
  scalar logL_noprice_b = Rot_No_price_pooled.@logl

  LR_boot_6(!b) = 2 * (logL_pi_b - logL_noprice_b)

next

' Compute statistics
scalar count_exceed_6 = 0
for !b = 1 to !nboot_lr
  if LR_boot_6(!b) >= LR_obs_6 then
    count_exceed_6 = count_exceed_6 + 1
  endif
next
scalar p_value_6 = count_exceed_6 / !nboot_lr

vector(!nboot_lr) LR_sorted_6 = @sort(LR_boot_6)
scalar cv90_boot_6 = LR_sorted_6(@round(0.90*!nboot_lr))
scalar cv95_boot_6 = LR_sorted_6(@round(0.95*!nboot_lr))
scalar cv99_boot_6 = LR_sorted_6(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' TEST 7: Unrestricted Relative vs Homogeneity
' Null: Homogeneity, Alternative: Unrestricted Relative
'===========================================================

' 9.7.1: Estimate null model (Homogeneity) with FIML (with SUR reset)
Rot_GLS_homog_pooled.sur
Rot_GLS_homog_pooled.fiml
Rot_GLS_homog_pooled.makeresids res_h1 res_h2 res_h3 res_h4 res_h5 res_h6 res_h7 res_h8 res_h9 res_h10

series fit_h1 = lhs_staples - res_h1
series fit_h2 = lhs_meat - res_h2
series fit_h3 = lhs_fish - res_h3
series fit_h4 = lhs_milk - res_h4
series fit_h5 = lhs_oils - res_h5
series fit_h6 = lhs_fruits - res_h6
series fit_h7 = lhs_vegetables - res_h7
series fit_h8 = lhs_other - res_h8
series fit_h9 = lhs_sweets - res_h9
series fit_h10 = lhs_beverages - res_h10

' 9.7.2: Get observed LR with LS/SUR reset
Unrest_Rel_FIML_pooled.ls
Unrest_Rel_FIML_pooled.fiml
scalar logL_unrest_obs = Unrest_Rel_FIML_pooled.@logl

Rot_GLS_homog_pooled.sur
Rot_GLS_homog_pooled.fiml
scalar logL_homog_obs = Rot_GLS_homog_pooled.@logl

scalar LR_obs_7 = 2 * (logL_unrest_obs - logL_homog_obs)

' 9.7.3: Bootstrap loop
vector(!nboot_lr) LR_boot_7

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_h1 + res_h1*v
  series lhs_meat = fit_h2 + res_h2*v
  series lhs_fish = fit_h3 + res_h3*v
  series lhs_milk = fit_h4 + res_h4*v
  series lhs_oils = fit_h5 + res_h5*v
  series lhs_fruits = fit_h6 + res_h6*v
  series lhs_vegetables = fit_h7 + res_h7*v
  series lhs_other = fit_h8 + res_h8*v
  series lhs_sweets = fit_h9 + res_h9*v
  series lhs_beverages = fit_h10 + res_h10*v

  Unrest_Rel_FIML_pooled.ls(noprint)
  Unrest_Rel_FIML_pooled.fiml(noprint)
  scalar logL_unrest_b = Unrest_Rel_FIML_pooled.@logl

  Rot_GLS_homog_pooled.sur(noprint)
  Rot_GLS_homog_pooled.fiml(noprint)
  scalar logL_homog_b = Rot_GLS_homog_pooled.@logl

  LR_boot_7(!b) = 2 * (logL_unrest_b - logL_homog_b)

next

' Compute statistics
scalar count_exceed_7 = 0
for !b = 1 to !nboot_lr
  if LR_boot_7(!b) >= LR_obs_7 then
    count_exceed_7 = count_exceed_7 + 1
  endif
next
scalar p_value_7 = count_exceed_7 / !nboot_lr

vector(!nboot_lr) LR_sorted_7 = @sort(LR_boot_7)
scalar cv90_boot_7 = LR_sorted_7(@round(0.90*!nboot_lr))
scalar cv95_boot_7 = LR_sorted_7(@round(0.95*!nboot_lr))
scalar cv99_boot_7 = LR_sorted_7(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' TEST 8: Unrestricted Relative vs Symmetry
' Null: Symmetry, Alternative: Unrestricted Relative
'===========================================================

' 9.8.1: Get observed LR with LS/SUR reset (residuals reused from Symmetry in Test 1)
Unrest_Rel_FIML_pooled.ls
Unrest_Rel_FIML_pooled.fiml
scalar logL_unrest_obs = Unrest_Rel_FIML_pooled.@logl

Rot_GLS_symmetry_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.fiml
scalar logL_symm_obs = Rot_GLS_symmetry_homog_pooled.@logl

scalar LR_obs_8 = 2 * (logL_unrest_obs - logL_symm_obs)

' 9.8.2: Bootstrap loop (using Symmetry residuals from TEST 1)
vector(!nboot_lr) LR_boot_8

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_s1 + res_s1*v
  series lhs_meat = fit_s2 + res_s2*v
  series lhs_fish = fit_s3 + res_s3*v
  series lhs_milk = fit_s4 + res_s4*v
  series lhs_oils = fit_s5 + res_s5*v
  series lhs_fruits = fit_s6 + res_s6*v
  series lhs_vegetables = fit_s7 + res_s7*v
  series lhs_other = fit_s8 + res_s8*v
  series lhs_sweets = fit_s9 + res_s9*v
  series lhs_beverages = fit_s10 + res_s10*v

  Unrest_Rel_FIML_pooled.ls(noprint)
  Unrest_Rel_FIML_pooled.fiml(noprint)
  scalar logL_unrest_b = Unrest_Rel_FIML_pooled.@logl

  Rot_GLS_symmetry_homog_pooled.sur(noprint)
  Rot_GLS_symmetry_homog_pooled.fiml(noprint)
  scalar logL_symm_b = Rot_GLS_symmetry_homog_pooled.@logl

  LR_boot_8(!b) = 2 * (logL_unrest_b - logL_symm_b)

next

' Compute statistics
scalar count_exceed_8 = 0
for !b = 1 to !nboot_lr
  if LR_boot_8(!b) >= LR_obs_8 then
    count_exceed_8 = count_exceed_8 + 1
  endif
next
scalar p_value_8 = count_exceed_8 / !nboot_lr

vector(!nboot_lr) LR_sorted_8 = @sort(LR_boot_8)
scalar cv90_boot_8 = LR_sorted_8(@round(0.90*!nboot_lr))
scalar cv95_boot_8 = LR_sorted_8(@round(0.95*!nboot_lr))
scalar cv99_boot_8 = LR_sorted_8(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' TEST 9: Unrestricted Relative vs Preference Independence
' Null: PI, Alternative: Unrestricted Relative
'===========================================================

' 9.9.1: Get observed LR with LS/SUR reset (residuals reused from PI in Test 2)
Unrest_Rel_FIML_pooled.ls
Unrest_Rel_FIML_pooled.fiml
scalar logL_unrest_obs = Unrest_Rel_FIML_pooled.@logl

Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
scalar logL_pi_obs = Rot_PI_beta_endog_pooled.@logl

scalar LR_obs_9 = 2 * (logL_unrest_obs - logL_pi_obs)

' 9.9.2: Bootstrap loop (using PI residuals from TEST 2)
vector(!nboot_lr) LR_boot_9

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_p1 + res_p1*v
  series lhs_meat = fit_p2 + res_p2*v
  series lhs_fish = fit_p3 + res_p3*v
  series lhs_milk = fit_p4 + res_p4*v
  series lhs_oils = fit_p5 + res_p5*v
  series lhs_fruits = fit_p6 + res_p6*v
  series lhs_vegetables = fit_p7 + res_p7*v
  series lhs_other = fit_p8 + res_p8*v
  series lhs_sweets = fit_p9 + res_p9*v
  series lhs_beverages = fit_p10 + res_p10*v

  Unrest_Rel_FIML_pooled.ls(noprint)
  Unrest_Rel_FIML_pooled.fiml(noprint)
  scalar logL_unrest_b = Unrest_Rel_FIML_pooled.@logl

  Rot_PI_beta_endog_pooled.sur(noprint)
  Rot_PI_beta_endog_pooled.fiml(noprint)
  scalar logL_pi_b = Rot_PI_beta_endog_pooled.@logl

  LR_boot_9(!b) = 2 * (logL_unrest_b - logL_pi_b)

next

' Compute statistics
scalar count_exceed_9 = 0
for !b = 1 to !nboot_lr
  if LR_boot_9(!b) >= LR_obs_9 then
    count_exceed_9 = count_exceed_9 + 1
  endif
next
scalar p_value_9 = count_exceed_9 / !nboot_lr

vector(!nboot_lr) LR_sorted_9 = @sort(LR_boot_9)
scalar cv90_boot_9 = LR_sorted_9(@round(0.90*!nboot_lr))
scalar cv95_boot_9 = LR_sorted_9(@round(0.95*!nboot_lr))
scalar cv99_boot_9 = LR_sorted_9(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' TEST 10: Unrestricted Relative vs No-Price Effect
' Null: No-Price, Alternative: Unrestricted Relative
'===========================================================

' 9.10.1: Get observed LR with LS/SUR reset (residuals reused from No-Price in Test 4)
Unrest_Rel_FIML_pooled.ls
Unrest_Rel_FIML_pooled.fiml
scalar logL_unrest_obs = Unrest_Rel_FIML_pooled.@logl

Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml
scalar logL_noprice_obs = Rot_No_price_pooled.@logl

scalar LR_obs_10 = 2 * (logL_unrest_obs - logL_noprice_obs)

' 9.10.2: Bootstrap loop (using No-Price residuals from TEST 4)
vector(!nboot_lr) LR_boot_10

rndseed !seed

for !b = 1 to !nboot_lr

  series v = 2*(rnd>0.5) - 1

  series lhs_staples = fit_n1 + res_n1*v
  series lhs_meat = fit_n2 + res_n2*v
  series lhs_fish = fit_n3 + res_n3*v
  series lhs_milk = fit_n4 + res_n4*v
  series lhs_oils = fit_n5 + res_n5*v
  series lhs_fruits = fit_n6 + res_n6*v
  series lhs_vegetables = fit_n7 + res_n7*v
  series lhs_other = fit_n8 + res_n8*v
  series lhs_sweets = fit_n9 + res_n9*v
  series lhs_beverages = fit_n10 + res_n10*v

  Unrest_Rel_FIML_pooled.ls(noprint)
  Unrest_Rel_FIML_pooled.fiml(noprint)
  scalar logL_unrest_b = Unrest_Rel_FIML_pooled.@logl

  Rot_No_price_pooled.sur(noprint)
  Rot_No_price_pooled.fiml(noprint)
  scalar logL_noprice_b = Rot_No_price_pooled.@logl

  LR_boot_10(!b) = 2 * (logL_unrest_b - logL_noprice_b)

next

' Compute statistics
scalar count_exceed_10 = 0
for !b = 1 to !nboot_lr
  if LR_boot_10(!b) >= LR_obs_10 then
    count_exceed_10 = count_exceed_10 + 1
  endif
next
scalar p_value_10 = count_exceed_10 / !nboot_lr

vector(!nboot_lr) LR_sorted_10 = @sort(LR_boot_10)
scalar cv90_boot_10 = LR_sorted_10(@round(0.90*!nboot_lr))
scalar cv95_boot_10 = LR_sorted_10(@round(0.95*!nboot_lr))
scalar cv99_boot_10 = LR_sorted_10(@round(0.99*!nboot_lr))

' Restore data
series lhs_staples = lhs_staples_orig
series lhs_meat = lhs_meat_orig
series lhs_fish = lhs_fish_orig
series lhs_milk = lhs_milk_orig
series lhs_oils = lhs_oils_orig
series lhs_fruits = lhs_fruits_orig
series lhs_vegetables = lhs_vegetables_orig
series lhs_other = lhs_other_orig
series lhs_sweets = lhs_sweets_orig
series lhs_beverages = lhs_beverages_orig


'===========================================================
' CREATE BOOTSTRAP LR TABLE
'===========================================================

table table_LR_bootstrap_models

table_LR_bootstrap_models(1,1) = "Bootstrap Likelihood-Ratio Statistics (FIML)"
table_LR_bootstrap_models(2,1) = "Bootstrap replications: " + @str(!nboot_lr) + " (seed: " + @str(!seed) + ")"
table_LR_bootstrap_models(3,1) = "(5% critical value; 1% critical value; d.f)"

table_LR_bootstrap_models(4,1) = "Alternative Models"
table_LR_bootstrap_models(4,2) = "Homogeneity"
table_LR_bootstrap_models(4,3) = "Symmetry"
table_LR_bootstrap_models(4,4) = "Preference Independence"
table_LR_bootstrap_models(4,5) = "No-Price Effect"

!row = 5

' Row 0: Unrestricted Relative
table_LR_bootstrap_models(!row, 1) = "Unrestricted Relative"
table_LR_bootstrap_models(!row, 2) = @str(LR_obs_7, "f.2")
table_LR_bootstrap_models(!row, 3) = @str(LR_obs_8, "f.2")
table_LR_bootstrap_models(!row, 4) = @str(LR_obs_9, "f.2")
table_LR_bootstrap_models(!row, 5) = @str(LR_obs_10, "f.2")
!row = !row + 1

table_LR_bootstrap_models(!row, 1) = " "
table_LR_bootstrap_models(!row, 2) = "(" + @str(cv95_boot_7, "f.2") + "; " + @str(cv99_boot_7, "f.2") + "; " + @str(df_ur_h) + ")"
table_LR_bootstrap_models(!row, 3) = "(" + @str(cv95_boot_8, "f.2") + "; " + @str(cv99_boot_8, "f.2") + "; " + @str(df_ur_s) + ")"
table_LR_bootstrap_models(!row, 4) = "(" + @str(cv95_boot_9, "f.2") + "; " + @str(cv99_boot_9, "f.2") + "; " + @str(df_ur_p) + ")"
table_LR_bootstrap_models(!row, 5) = "(" + @str(cv95_boot_10, "f.2") + "; " + @str(cv99_boot_10, "f.2") + "; " + @str(df_ur_n) + ")"
!row = !row + 1

' Row 1: Homogeneity
table_LR_bootstrap_models(!row, 1) = "Homogeneity"
table_LR_bootstrap_models(!row, 2) = "-"
table_LR_bootstrap_models(!row, 3) = @str(LR_obs_1, "f.2")
table_LR_bootstrap_models(!row, 4) = @str(LR_obs_2, "f.2")
table_LR_bootstrap_models(!row, 5) = @str(LR_obs_4, "f.2")
!row = !row + 1

table_LR_bootstrap_models(!row, 1) = " "
table_LR_bootstrap_models(!row, 2) = " "
table_LR_bootstrap_models(!row, 3) = "(" + @str(cv95_boot_1, "f.2") + "; " + @str(cv99_boot_1, "f.2") + "; " + @str(df_h_s) + ")"
table_LR_bootstrap_models(!row, 4) = "(" + @str(cv95_boot_2, "f.2") + "; " + @str(cv99_boot_2, "f.2") + "; " + @str(df_h_p) + ")"
table_LR_bootstrap_models(!row, 5) = "(" + @str(cv95_boot_4, "f.2") + "; " + @str(cv99_boot_4, "f.2") + "; " + @str(df_h_n) + ")"
!row = !row + 1

' Row 2: Symmetry
table_LR_bootstrap_models(!row, 1) = "Symmetry"
table_LR_bootstrap_models(!row, 2) = "-"
table_LR_bootstrap_models(!row, 3) = "-"
table_LR_bootstrap_models(!row, 4) = @str(LR_obs_3, "f.2")
table_LR_bootstrap_models(!row, 5) = @str(LR_obs_5, "f.2")
!row = !row + 1

table_LR_bootstrap_models(!row, 1) = " "
table_LR_bootstrap_models(!row, 2) = " "
table_LR_bootstrap_models(!row, 3) = " "
table_LR_bootstrap_models(!row, 4) = "(" + @str(cv95_boot_3, "f.2") + "; " + @str(cv99_boot_3, "f.2") + "; " + @str(df_s_p) + ")"
table_LR_bootstrap_models(!row, 5) = "(" + @str(cv95_boot_5, "f.2") + "; " + @str(cv99_boot_5, "f.2") + "; " + @str(df_s_n) + ")"
!row = !row + 1

' Row 3: Preference Independence
table_LR_bootstrap_models(!row, 1) = "Preference Independence"
table_LR_bootstrap_models(!row, 2) = "-"
table_LR_bootstrap_models(!row, 3) = "-"
table_LR_bootstrap_models(!row, 4) = "-"
table_LR_bootstrap_models(!row, 5) = @str(LR_obs_6, "f.2")
!row = !row + 1

table_LR_bootstrap_models(!row, 1) = " "
table_LR_bootstrap_models(!row, 2) = " "
table_LR_bootstrap_models(!row, 3) = " "
table_LR_bootstrap_models(!row, 4) = " "
table_LR_bootstrap_models(!row, 5) = "(" + @str(cv95_boot_6, "f.2") + "; " + @str(cv99_boot_6, "f.2") + "; " + @str(df_p_n) + ")"
!row = !row + 1

' Blank row
!row = !row + 1

' Footnote
table_LR_bootstrap_models(!row, 1) = "Note: Critical values are bootstrap-based (5% and 1% levels). FIML used consistently."
!row = !row + 1
table_LR_bootstrap_models(!row, 1) = "SUR applied before FIML for restricted models; LS applied before FIML for unrestricted relative."
!row = !row + 1
table_LR_bootstrap_models(!row, 1) = "Bootstrap replications: " + @str(!nboot_lr) + ". Seed: " + @str(!seed) + ". d.f = difference in price parameters."

show table_LR_bootstrap_models

'@uiprompt("Bootstrap LR Tests Complete!" _
'  + @chr(13) + "Using FIML for BOTH residuals and estimation" _
'  + @chr(13) + "SUR/LS applied before FIML to prevent contamination" _
'  + @chr(13) + "Replications: " + @str(!nboot_lr) _
'  + @chr(13) + @chr(13) + "Observed LR Statistics:" _
'  + @chr(13) + "Test 1 (H vs S): " + @str(LR_obs_1) _
'  + @chr(13) + "Test 2 (H vs PI): " + @str(LR_obs_2) _
'  + @chr(13) + "Test 3 (S vs PI): " + @str(LR_obs_3) _
'  + @chr(13) + "Test 4 (H vs NP): " + @str(LR_obs_4) _
'  + @chr(13) + "Test 5 (S vs NP): " + @str(LR_obs_5) _
'  + @chr(13) + "Test 6 (PI vs NP): " + @str(LR_obs_6) _
'  + @chr(13) + "Test 7 (UR vs H): " + @str(LR_obs_7) _
'  + @chr(13) + "Test 8 (UR vs S): " + @str(LR_obs_8) _
'  + @chr(13) + "Test 9 (UR vs PI): " + @str(LR_obs_9) _
'  + @chr(13) + "Test 10 (UR vs NP): " + @str(LR_obs_10))

' Restore baseline estimates
Unrest_Rel_FIML_pooled.ls
Unrest_Rel_FIML_pooled.fiml
Rot_GLS_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.sur
Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml

'===========================================================
' POOLING TEST: Can 2017 and 2021 Data Be Combined?


'===========================================================
' SECTION 10: POOLING TEST
'===========================================================
' Test whether 2017 and 2021 data can be pooled
'
' Null hypothesis: Structural parameters are stable across years
' Alternative: Parameters differ between 2017 and 2021
'
' Method: Likelihood ratio test
'   LR = 2  x  [(L_2017 + L_2021) - L_pooled]
'   Under H0: LR ~ χ²(df) where df = number of estimated parameters
'
' Procedure for each model:
'   1. Estimate on 2017 data only → logL_2017
'   2. Estimate on 2021 data only → logL_2021
'   3. Estimate on pooled data → logL_pooled
'   4. Compute LR statistic and compare to critical values
'
' If LR > critical value: Reject pooling (parameters differ across years)
' If LR <= critical value: Accept pooling (parameters stable across years)

' POOLING TEST: Can 2017 and 2021 Data Be Combined?
' Tests whether structural parameters are stable across years
'===========================================================

' Create year dummy variables for year-specific phi model
series year2017 = (year=2017)
series year2021 = (year=2021)

'-----------------------------------------------------------
' DEFINE SYSTEM FOR YEAR-SPECIFIC PI MODEL (POOLING TEST)
'-----------------------------------------------------------
' This system allows income flexibility (phi) to differ between 2017 and 2021
' Used specifically for pooling test to determine if year-specific phi
' is sufficient to explain structural differences between years
'
' Specification: Same as Section 6.5b but with different name for organization
' phi_t = c(21) for 2017, c(22) for 2021

system Rot_PI_beta_endog_pool_pooltest

Rot_PI_beta_endog_pool_pooltest.append lhs_staples    = c(1)  + c(11)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_staples    + c(11))*( ln_staples_p    - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

Rot_PI_beta_endog_pool_pooltest.append lhs_meat       = c(2)  + c(12)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_meat       + c(12))*( ln_meat_p       - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

Rot_PI_beta_endog_pool_pooltest.append lhs_fish       = c(3)  + c(13)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_fish       + c(13))*( ln_fish_p       - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

Rot_PI_beta_endog_pool_pooltest.append lhs_milk       = c(4)  + c(14)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_milk       + c(14))*( ln_milk_p       - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

Rot_PI_beta_endog_pool_pooltest.append lhs_oils       = c(5)  + c(15)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_oils       + c(15))*( ln_oils_p       - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

Rot_PI_beta_endog_pool_pooltest.append lhs_fruits     = c(6)  + c(16)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_fruits     + c(16))*( ln_fruits_p     - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

Rot_PI_beta_endog_pool_pooltest.append lhs_vegetables = c(7)  + c(17)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_vegetables + c(17))*( ln_vegetables_p - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

Rot_PI_beta_endog_pool_pooltest.append lhs_other      = c(8)  + c(18)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_other      + c(18))*( ln_other_p      - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

Rot_PI_beta_endog_pool_pooltest.append lhs_sweets     = c(9)  + c(19)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_sweets     + c(19))*( ln_sweets_p     - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))

Rot_PI_beta_endog_pool_pooltest.append lhs_beverages  = c(10) + c(20)*logQ + (c(21)*year2017 + c(22)*year2021)*(w_beverages  + c(20))*( ln_beverages_p  - ((w_staples    + c(11))*ln_staples_p    + (w_meat       + c(12))*ln_meat_p       + (w_fish       + c(13))*ln_fish_p       + (w_milk       + c(14))*ln_milk_p       + (w_oils       + c(15))*ln_oils_p       + (w_fruits     + c(16))*ln_fruits_p     + (w_vegetables + c(17))*ln_vegetables_p + (w_other      + c(18))*ln_other_p      + (w_sweets     + c(19))*ln_sweets_p     + (w_beverages  + c(20))*ln_beverages_p  + (w_alcohol - (c(11)+c(12)+c(13)+c(14)+c(15)+c(16)+c(17)+c(18)+c(19)+c(20)))*ln_alcohol_p))


'-----------------------------------------------------------
' TEST: HOMOGENEITY MODEL
'-----------------------------------------------------------

' Estimate for 2017 only
smpl @all if year=2017
Rot_GLS_homog_pooled.sur
Rot_GLS_homog_pooled.fiml
scalar logL_homog_2017 = Rot_GLS_homog_pooled.@logl
scalar ncoef_homog_test = Rot_GLS_homog_pooled.@ncoefs

' Estimate for 2021 only
smpl @all if year=2021
Rot_GLS_homog_pooled.sur
Rot_GLS_homog_pooled.fiml
scalar logL_homog_2021 = Rot_GLS_homog_pooled.@logl

' Estimate pooled (both years) - already done in SECTION B
smpl @all if year=2017 or year=2021
Rot_GLS_homog_pooled.sur
Rot_GLS_homog_pooled.fiml
scalar logL_homog_pooled = Rot_GLS_homog_pooled.@logl

' Compute LR statistic
scalar logL_homog_separate = logL_homog_2017 + logL_homog_2021
scalar LR_pool_homog = 2 * (logL_homog_separate - logL_homog_pooled)
scalar df_pool_homog = ncoef_homog_test
scalar cv5_pool_homog = @qchisq(0.95, df_pool_homog)
scalar cv1_pool_homog = @qchisq(0.99, df_pool_homog)

' Decision
string decision_homog
if LR_pool_homog > cv5_pool_homog then
  decision_homog = "Reject Pooling"
else
  decision_homog = "Accept Pooling"
endif


'-----------------------------------------------------------
' TEST: SYMMETRY + HOMOGENEITY MODEL
'-----------------------------------------------------------

' Estimate for 2017 only
smpl @all if year=2017
Rot_GLS_symmetry_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.fiml
scalar logL_symm_2017 = Rot_GLS_symmetry_homog_pooled.@logl
scalar ncoef_symm_test = Rot_GLS_symmetry_homog_pooled.@ncoefs

' Estimate for 2021 only
smpl @all if year=2021
Rot_GLS_symmetry_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.fiml
scalar logL_symm_2021 = Rot_GLS_symmetry_homog_pooled.@logl

' Estimate pooled (both years)
smpl @all if year=2017 or year=2021
Rot_GLS_symmetry_homog_pooled.sur
Rot_GLS_symmetry_homog_pooled.fiml
scalar logL_symm_pooled = Rot_GLS_symmetry_homog_pooled.@logl

' Compute LR statistic
scalar logL_symm_separate = logL_symm_2017 + logL_symm_2021
scalar LR_pool_symm = 2 * (logL_symm_separate - logL_symm_pooled)
scalar df_pool_symm = ncoef_symm_test
scalar cv5_pool_symm = @qchisq(0.95, df_pool_symm)
scalar cv1_pool_symm = @qchisq(0.99, df_pool_symm)

' Decision
string decision_symm
if LR_pool_symm > cv5_pool_symm then
  decision_symm = "Reject Pooling"
else
  decision_symm = "Accept Pooling"
endif


'-----------------------------------------------------------
' TEST: PREFERENCE INDEPENDENCE (PI) MODEL
'-----------------------------------------------------------

' Estimate for 2017 only
smpl @all if year=2017
Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
scalar logL_pi_2017 = Rot_PI_beta_endog_pooled.@logl
scalar ncoef_pi_test = Rot_PI_beta_endog_pooled.@ncoefs

' Estimate for 2021 only
smpl @all if year=2021
Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
scalar logL_pi_2021 = Rot_PI_beta_endog_pooled.@logl

' Estimate pooled (both years)
smpl @all if year=2017 or year=2021
Rot_PI_beta_endog_pooled.sur
Rot_PI_beta_endog_pooled.fiml
scalar logL_pi_pooled = Rot_PI_beta_endog_pooled.@logl

' Compute LR statistic
scalar logL_pi_separate = logL_pi_2017 + logL_pi_2021
scalar LR_pool_pi = 2 * (logL_pi_separate - logL_pi_pooled)
scalar df_pool_pi = ncoef_pi_test
scalar cv5_pool_pi = @qchisq(0.95, df_pool_pi)
scalar cv1_pool_pi = @qchisq(0.99, df_pool_pi)

' Decision
string decision_pi
if LR_pool_pi > cv5_pool_pi then
  decision_pi = "Reject Pooling"
else
  decision_pi = "Accept Pooling"
endif


'-----------------------------------------------------------
' TEST: PREFERENCE INDEPENDENCE WITH YEAR-SPECIFIC PHI
'-----------------------------------------------------------

' Estimate for 2017 only
smpl @all if year=2017

' Initialize starting values
c(1)  = 0
c(2)  = 0
c(3)  = 0
c(4)  = 0
c(5)  = 0
c(6)  = 0
c(7)  = 0
c(8)  = 0
c(9)  = 0
c(10) = 0
c(11) = beta_staples
c(12) = beta_meat
c(13) = beta_fish
c(14) = beta_milk
c(15) = beta_oils
c(16) = beta_fruits
c(17) = beta_vegetables
c(18) = beta_other
c(19) = beta_sweets
c(20) = beta_beverages
c(21) = -0.5
c(22) = -0.5

'Rot_PI_beta_endog_pool_pooltest.sur
Rot_PI_beta_endog_pool_pooltest.fiml
scalar logL_pi_year_2017 = Rot_PI_beta_endog_pool_pooltest.@logl
scalar ncoef_pi_year_test = Rot_PI_beta_endog_pool_pooltest.@ncoefs

' Estimate for 2021 only
smpl @all if year=2021

' Re-initialize starting values
c(1)  = 0
c(2)  = 0
c(3)  = 0
c(4)  = 0
c(5)  = 0
c(6)  = 0
c(7)  = 0
c(8)  = 0
c(9)  = 0
c(10) = 0
c(11) = beta_staples
c(12) = beta_meat
c(13) = beta_fish
c(14) = beta_milk
c(15) = beta_oils
c(16) = beta_fruits
c(17) = beta_vegetables
c(18) = beta_other
c(19) = beta_sweets
c(20) = beta_beverages
c(21) = -0.5
c(22) = -0.5

'Rot_PI_beta_endog_pool_pooltest.sur
Rot_PI_beta_endog_pool_pooltest.fiml
scalar logL_pi_year_2021 = Rot_PI_beta_endog_pool_pooltest.@logl

' Estimate pooled (both years)
smpl @all if year=2017 or year=2021

' Re-initialize starting values
c(1)  = 0
c(2)  = 0
c(3)  = 0
c(4)  = 0
c(5)  = 0
c(6)  = 0
c(7)  = 0
c(8)  = 0
c(9)  = 0
c(10) = 0
c(11) = beta_staples
c(12) = beta_meat
c(13) = beta_fish
c(14) = beta_milk
c(15) = beta_oils
c(16) = beta_fruits
c(17) = beta_vegetables
c(18) = beta_other
c(19) = beta_sweets
c(20) = beta_beverages
c(21) = -0.5
c(22) = -0.5

'Rot_PI_beta_endog_pool_pooltest.sur
Rot_PI_beta_endog_pool_pooltest.fiml
scalar logL_pi_year_pooled = Rot_PI_beta_endog_pool_pooltest.@logl

' Compute LR statistic
scalar logL_pi_year_separate = logL_pi_year_2017 + logL_pi_year_2021
scalar LR_pool_pi_year = 2 * (logL_pi_year_separate - logL_pi_year_pooled)
scalar df_pool_pi_year = ncoef_pi_year_test
scalar cv5_pool_pi_year = @qchisq(0.95, df_pool_pi_year)
scalar cv1_pool_pi_year = @qchisq(0.99, df_pool_pi_year)

' Decision
string decision_pi_year
if LR_pool_pi_year > cv5_pool_pi_year then
  decision_pi_year = "Reject Pooling"
else
  decision_pi_year = "Accept Pooling"
endif


'-----------------------------------------------------------
' TEST: NO-PRICE EFFECT MODEL
'-----------------------------------------------------------

' Estimate for 2017 only
smpl @all if year=2017
Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml
scalar logL_noprice_2017 = Rot_No_price_pooled.@logl
scalar ncoef_noprice_test = Rot_No_price_pooled.@ncoefs

' Estimate for 2021 only
smpl @all if year=2021
Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml
scalar logL_noprice_2021 = Rot_No_price_pooled.@logl

' Estimate pooled (both years)
smpl @all if year=2017 or year=2021
Rot_No_price_pooled.sur
Rot_No_price_pooled.fiml
scalar logL_noprice_pooled = Rot_No_price_pooled.@logl

' Compute LR statistic
scalar logL_noprice_separate = logL_noprice_2017 + logL_noprice_2021
scalar LR_pool_noprice = 2 * (logL_noprice_separate - logL_noprice_pooled)
scalar df_pool_noprice = ncoef_noprice_test
scalar cv5_pool_noprice = @qchisq(0.95, df_pool_noprice)
scalar cv1_pool_noprice = @qchisq(0.99, df_pool_noprice)

' Decision
string decision_noprice
if LR_pool_noprice > cv5_pool_noprice then
  decision_noprice = "Reject Pooling"
else
  decision_noprice = "Accept Pooling"
endif


'-----------------------------------------------------------
' CREATE POOLING TEST RESULTS TABLE
'-----------------------------------------------------------

table table_pooling_tests_2017_2021

table_pooling_tests_2017_2021(1,1) = "Pooling Test Results: Can 2017 and 2021 Data Be Combined?"
table_pooling_tests_2017_2021(2,1) = "Null Hypothesis: Structural parameters are stable across years (pooling is valid)"
table_pooling_tests_2017_2021(3,1) = " "

table_pooling_tests_2017_2021(4,1) = "Model"
table_pooling_tests_2017_2021(4,2) = "LR Statistic"
table_pooling_tests_2017_2021(4,3) = "5% CV"
table_pooling_tests_2017_2021(4,4) = "1% CV"
table_pooling_tests_2017_2021(4,5) = "d.f"
table_pooling_tests_2017_2021(4,6) = "Decision"

!row = 5

' Row 1: Homogeneity
table_pooling_tests_2017_2021(!row, 1) = "Homogeneity"
table_pooling_tests_2017_2021(!row, 2) = @str(LR_pool_homog, "f.2")
table_pooling_tests_2017_2021(!row, 3) = @str(cv5_pool_homog, "f.2")
table_pooling_tests_2017_2021(!row, 4) = @str(cv1_pool_homog, "f.2")
table_pooling_tests_2017_2021(!row, 5) = @str(df_pool_homog)
table_pooling_tests_2017_2021(!row, 6) = decision_homog
!row = !row + 1

' Row 2: Symmetry + Homogeneity
table_pooling_tests_2017_2021(!row, 1) = "Symmetry + Homogeneity"
table_pooling_tests_2017_2021(!row, 2) = @str(LR_pool_symm, "f.2")
table_pooling_tests_2017_2021(!row, 3) = @str(cv5_pool_symm, "f.2")
table_pooling_tests_2017_2021(!row, 4) = @str(cv1_pool_symm, "f.2")
table_pooling_tests_2017_2021(!row, 5) = @str(df_pool_symm)
table_pooling_tests_2017_2021(!row, 6) = decision_symm
!row = !row + 1

' Row 3: Preference Independence
table_pooling_tests_2017_2021(!row, 1) = "Preference Independence"
table_pooling_tests_2017_2021(!row, 2) = @str(LR_pool_pi, "f.2")
table_pooling_tests_2017_2021(!row, 3) = @str(cv5_pool_pi, "f.2")
table_pooling_tests_2017_2021(!row, 4) = @str(cv1_pool_pi, "f.2")
table_pooling_tests_2017_2021(!row, 5) = @str(df_pool_pi)
table_pooling_tests_2017_2021(!row, 6) = decision_pi
!row = !row + 1

' Row 4: No-Price Effect
table_pooling_tests_2017_2021(!row, 1) = "No-Price Effect"
table_pooling_tests_2017_2021(!row, 2) = @str(LR_pool_noprice, "f.2")
table_pooling_tests_2017_2021(!row, 3) = @str(cv5_pool_noprice, "f.2")
table_pooling_tests_2017_2021(!row, 4) = @str(cv1_pool_noprice, "f.2")
table_pooling_tests_2017_2021(!row, 5) = @str(df_pool_noprice)
table_pooling_tests_2017_2021(!row, 6) = decision_noprice
!row = !row + 1

' Blank row
!row = !row + 1

' Footnotes
table_pooling_tests_2017_2021(!row, 1) = "Note: LR statistic = 2  x  [(logL_2017 + logL_2021) - logL_pooled]"
!row = !row + 1
table_pooling_tests_2017_2021(!row, 1) = "If LR > 5% CV: Reject pooling (structural change between years)"
!row = !row + 1
table_pooling_tests_2017_2021(!row, 1) = "If LR < 5% CV: Accept pooling (parameters stable across years)"
!row = !row + 1
table_pooling_tests_2017_2021(!row, 1) = "d.f = number of parameters in one model (restriction: same parameters in both years)"

show table_pooling_tests_2017_2021

' Restore pooled sample for subsequent analysis
smpl @all if year=2017 or year=2021



' SECTION 11: POOLING TEST (BOOTSTRAP) - LOOPED VERSION
'===========================================================
' Bootstrap version of pooling tests for THREE sample segments:
'   1. Low Expenditure (Q1 & Q2)
'   2. High Expenditure (Q3 & Q4)
'   3. All Quartiles (Full Pooled Sample)
'
' Method: Wild residual bootstrap for likelihood ratio statistics
'   - Uses bootstrap methodology from Section 9
'   - Applies to pooling test framework from Section 10
'
' For each model and each sample segment:
'   1. Define fresh systems with unique names (Sys_BT_*) to avoid conflicts
'   2. Estimate null model (pooled 2017+2021) with FIML
'   3. Extract residuals and fitted values
'   4. Get observed LR statistic: LR_obs = 2×[(logL_2017 + logL_2021) - logL_pooled]
'   5. Bootstrap loop:
'      a. Apply wild multiplier (±1) to residuals
'      b. Re-estimate on 2017 only, 2021 only, and pooled
'      c. Compute LR_boot = 2×[(logL_2017_boot + logL_2021_boot) - logL_pooled_boot]
'   6. p-value = proportion of bootstrap LR >= observed LR
'   7. Critical values from bootstrap distribution
'
' Tests included (for each segment):
'   1. Homogeneity
'   2. Symmetry + Homogeneity
'   3. No-Price Effect
'===========================================================

!nboot_pool = nboot_run  ' Number of bootstrap replications
!seed_pool = 12345

' Define number of sample segments
!n_seg_bt = 3

' Segment labels
svector(!n_seg_bt) seg_label_bt
seg_label_bt(1) = "Low Expenditure (Q1 & Q2)"
seg_label_bt(2) = "High Expenditure (Q3 & Q4)"
seg_label_bt(3) = "All Quartiles (Pooled)"

' Segment suffixes for unique naming
svector(!n_seg_bt) seg_suff_bt
seg_suff_bt(1) = "S1"
seg_suff_bt(2) = "S2"
seg_suff_bt(3) = "S3"

' Table names for each segment
svector(!n_seg_bt) tbl_name_bt
tbl_name_bt(1) = "table_boot_2017vs2021_pooltest_lowexp"
tbl_name_bt(2) = "table_boot_2017vs2021_pooltest_highexp"
tbl_name_bt(3) = "table_boot_2017vs2021_pooltest_allexp"

' Backup original LHS (if not already done)
series lhs_staples_pool_orig = lhs_staples
series lhs_meat_pool_orig = lhs_meat
series lhs_fish_pool_orig = lhs_fish
series lhs_milk_pool_orig = lhs_milk
series lhs_oils_pool_orig = lhs_oils
series lhs_fruits_pool_orig = lhs_fruits
series lhs_vegetables_pool_orig = lhs_vegetables
series lhs_other_pool_orig = lhs_other
series lhs_sweets_pool_orig = lhs_sweets
series lhs_beverages_pool_orig = lhs_beverages


'===========================================================
' BEGIN LOOP: Bootstrap Pooling Tests for Each Sample Segment
'===========================================================

for !seg = 1 to !n_seg_bt

  %seg_suff = seg_suff_bt(!seg)
  %seg_label = seg_label_bt(!seg)
  %tbl_name = tbl_name_bt(!seg)

  '-----------------------------------------------------------
  ' 11.0: Define sample conditions for this segment
  '-----------------------------------------------------------
  
  if !seg = 1 then
    ' Low Expenditure (Q1 & Q2)
    %samp_2017 = "@all if year=2017 and (quart_exppercapppp=""Q1"" or quart_exppercapppp=""Q2"")"
    %samp_2021 = "@all if year=2021 and (quart_exppercapppp=""Q1"" or quart_exppercapppp=""Q2"")"
    %samp_both = "@all if (year=2017 or year=2021) and (quart_exppercapppp=""Q1"" or quart_exppercapppp=""Q2"")"
  else
    if !seg = 2 then
      ' High Expenditure (Q3 & Q4)
      %samp_2017 = "@all if year=2017 and (quart_exppercapppp=""Q3"" or quart_exppercapppp=""Q4"")"
      %samp_2021 = "@all if year=2021 and (quart_exppercapppp=""Q3"" or quart_exppercapppp=""Q4"")"
      %samp_both = "@all if (year=2017 or year=2021) and (quart_exppercapppp=""Q3"" or quart_exppercapppp=""Q4"")"
    else
      ' All Quartiles (Full Pooled)
      %samp_2017 = "@all if year=2017"
      %samp_2021 = "@all if year=2021"
      %samp_both = "@all if year=2017 or year=2021"
    endif
  endif


  '===========================================================
  ' TEST 1: HOMOGENEITY POOLING TEST (BOOTSTRAP)
  '===========================================================

  ' 11.1.1: Create and estimate homogeneity system with unique name
  %sys_h = "Sys_BT_H_" + %seg_suff
  system {%sys_h}

  {%sys_h}.append lhs_staples = c(1) + c(11)*logQ + c(101)*ln_staples_p + c(102)*ln_meat_p + c(103)*ln_fish_p + c(104)*ln_milk_p + c(105)*ln_oils_p + c(106)*ln_fruits_p + c(107)*ln_vegetables_p + c(108)*ln_other_p + c(109)*ln_sweets_p + c(110)*ln_beverages_p - (c(101)+c(102)+c(103)+c(104)+c(105)+c(106)+c(107)+c(108)+c(109)+c(110))*ln_alcohol_p
  {%sys_h}.append lhs_meat = c(2) + c(12)*logQ + c(111)*ln_staples_p + c(112)*ln_meat_p + c(113)*ln_fish_p + c(114)*ln_milk_p + c(115)*ln_oils_p + c(116)*ln_fruits_p + c(117)*ln_vegetables_p + c(118)*ln_other_p + c(119)*ln_sweets_p + c(120)*ln_beverages_p - (c(111)+c(112)+c(113)+c(114)+c(115)+c(116)+c(117)+c(118)+c(119)+c(120))*ln_alcohol_p
  {%sys_h}.append lhs_fish = c(3) + c(13)*logQ + c(121)*ln_staples_p + c(122)*ln_meat_p + c(123)*ln_fish_p + c(124)*ln_milk_p + c(125)*ln_oils_p + c(126)*ln_fruits_p + c(127)*ln_vegetables_p + c(128)*ln_other_p + c(129)*ln_sweets_p + c(130)*ln_beverages_p - (c(121)+c(122)+c(123)+c(124)+c(125)+c(126)+c(127)+c(128)+c(129)+c(130))*ln_alcohol_p
  {%sys_h}.append lhs_milk = c(4) + c(14)*logQ + c(131)*ln_staples_p + c(132)*ln_meat_p + c(133)*ln_fish_p + c(134)*ln_milk_p + c(135)*ln_oils_p + c(136)*ln_fruits_p + c(137)*ln_vegetables_p + c(138)*ln_other_p + c(139)*ln_sweets_p + c(140)*ln_beverages_p - (c(131)+c(132)+c(133)+c(134)+c(135)+c(136)+c(137)+c(138)+c(139)+c(140))*ln_alcohol_p
  {%sys_h}.append lhs_oils = c(5) + c(15)*logQ + c(141)*ln_staples_p + c(142)*ln_meat_p + c(143)*ln_fish_p + c(144)*ln_milk_p + c(145)*ln_oils_p + c(146)*ln_fruits_p + c(147)*ln_vegetables_p + c(148)*ln_other_p + c(149)*ln_sweets_p + c(150)*ln_beverages_p - (c(141)+c(142)+c(143)+c(144)+c(145)+c(146)+c(147)+c(148)+c(149)+c(150))*ln_alcohol_p
  {%sys_h}.append lhs_fruits = c(6) + c(16)*logQ + c(151)*ln_staples_p + c(152)*ln_meat_p + c(153)*ln_fish_p + c(154)*ln_milk_p + c(155)*ln_oils_p + c(156)*ln_fruits_p + c(157)*ln_vegetables_p + c(158)*ln_other_p + c(159)*ln_sweets_p + c(160)*ln_beverages_p - (c(151)+c(152)+c(153)+c(154)+c(155)+c(156)+c(157)+c(158)+c(159)+c(160))*ln_alcohol_p
  {%sys_h}.append lhs_vegetables = c(7) + c(17)*logQ + c(161)*ln_staples_p + c(162)*ln_meat_p + c(163)*ln_fish_p + c(164)*ln_milk_p + c(165)*ln_oils_p + c(166)*ln_fruits_p + c(167)*ln_vegetables_p + c(168)*ln_other_p + c(169)*ln_sweets_p + c(170)*ln_beverages_p - (c(161)+c(162)+c(163)+c(164)+c(165)+c(166)+c(167)+c(168)+c(169)+c(170))*ln_alcohol_p
  {%sys_h}.append lhs_other = c(8) + c(18)*logQ + c(171)*ln_staples_p + c(172)*ln_meat_p + c(173)*ln_fish_p + c(174)*ln_milk_p + c(175)*ln_oils_p + c(176)*ln_fruits_p + c(177)*ln_vegetables_p + c(178)*ln_other_p + c(179)*ln_sweets_p + c(180)*ln_beverages_p - (c(171)+c(172)+c(173)+c(174)+c(175)+c(176)+c(177)+c(178)+c(179)+c(180))*ln_alcohol_p
  {%sys_h}.append lhs_sweets = c(9) + c(19)*logQ + c(181)*ln_staples_p + c(182)*ln_meat_p + c(183)*ln_fish_p + c(184)*ln_milk_p + c(185)*ln_oils_p + c(186)*ln_fruits_p + c(187)*ln_vegetables_p + c(188)*ln_other_p + c(189)*ln_sweets_p + c(190)*ln_beverages_p - (c(181)+c(182)+c(183)+c(184)+c(185)+c(186)+c(187)+c(188)+c(189)+c(190))*ln_alcohol_p
  {%sys_h}.append lhs_beverages = c(10) + c(20)*logQ + c(191)*ln_staples_p + c(192)*ln_meat_p + c(193)*ln_fish_p + c(194)*ln_milk_p + c(195)*ln_oils_p + c(196)*ln_fruits_p + c(197)*ln_vegetables_p + c(198)*ln_other_p + c(199)*ln_sweets_p + c(200)*ln_beverages_p - (c(191)+c(192)+c(193)+c(194)+c(195)+c(196)+c(197)+c(198)+c(199)+c(200))*ln_alcohol_p

  ' Estimate on pooled sample and extract residuals
  smpl {%samp_both}
  {%sys_h}.sur
  {%sys_h}.fiml
  {%sys_h}.makeresids res_h1 res_h2 res_h3 res_h4 res_h5 res_h6 res_h7 res_h8 res_h9 res_h10

  series fit_h1 = lhs_staples - res_h1
  series fit_h2 = lhs_meat - res_h2
  series fit_h3 = lhs_fish - res_h3
  series fit_h4 = lhs_milk - res_h4
  series fit_h5 = lhs_oils - res_h5
  series fit_h6 = lhs_fruits - res_h6
  series fit_h7 = lhs_vegetables - res_h7
  series fit_h8 = lhs_other - res_h8
  series fit_h9 = lhs_sweets - res_h9
  series fit_h10 = lhs_beverages - res_h10

  ' Get observed LR statistic
  smpl {%samp_2017}
  {%sys_h}.sur(noprint)
  {%sys_h}.fiml(noprint)
  scalar logL_h_2017_obs = {%sys_h}.@logl

  smpl {%samp_2021}
  {%sys_h}.sur(noprint)
  {%sys_h}.fiml(noprint)
  scalar logL_h_2021_obs = {%sys_h}.@logl

  smpl {%samp_both}
  {%sys_h}.sur(noprint)
  {%sys_h}.fiml(noprint)
  scalar logL_h_both_obs = {%sys_h}.@logl

  scalar LR_obs_h = 2 * ((logL_h_2017_obs + logL_h_2021_obs) - logL_h_both_obs)

  ' Bootstrap loop
  vector(!nboot_pool) LR_boot_h
  rndseed !seed_pool

  for !b = 1 to !nboot_pool
    series v_bt = 2*(rnd>0.5) - 1

    series lhs_staples = fit_h1 + res_h1*v_bt
    series lhs_meat = fit_h2 + res_h2*v_bt
    series lhs_fish = fit_h3 + res_h3*v_bt
    series lhs_milk = fit_h4 + res_h4*v_bt
    series lhs_oils = fit_h5 + res_h5*v_bt
    series lhs_fruits = fit_h6 + res_h6*v_bt
    series lhs_vegetables = fit_h7 + res_h7*v_bt
    series lhs_other = fit_h8 + res_h8*v_bt
    series lhs_sweets = fit_h9 + res_h9*v_bt
    series lhs_beverages = fit_h10 + res_h10*v_bt

    smpl {%samp_2017}
    {%sys_h}.sur(noprint)
    {%sys_h}.fiml(noprint)
    scalar logL_h_2017_b = {%sys_h}.@logl

    smpl {%samp_2021}
    {%sys_h}.sur(noprint)
    {%sys_h}.fiml(noprint)
    scalar logL_h_2021_b = {%sys_h}.@logl

    smpl {%samp_both}
    {%sys_h}.sur(noprint)
    {%sys_h}.fiml(noprint)
    scalar logL_h_both_b = {%sys_h}.@logl

    LR_boot_h(!b) = 2 * ((logL_h_2017_b + logL_h_2021_b) - logL_h_both_b)
  next

  ' Compute p-value and critical values
  scalar count_h = 0
  for !b = 1 to !nboot_pool
    if LR_boot_h(!b) >= LR_obs_h then
      count_h = count_h + 1
    endif
  next
  scalar pval_h = count_h / !nboot_pool

  vector(!nboot_pool) LR_sort_h = @sort(LR_boot_h)
  scalar cv90_h = LR_sort_h(@round(0.90*!nboot_pool))
  scalar cv95_h = LR_sort_h(@round(0.95*!nboot_pool))
  scalar cv99_h = LR_sort_h(@round(0.99*!nboot_pool))

  ' Restore data
  series lhs_staples = lhs_staples_pool_orig
  series lhs_meat = lhs_meat_pool_orig
  series lhs_fish = lhs_fish_pool_orig
  series lhs_milk = lhs_milk_pool_orig
  series lhs_oils = lhs_oils_pool_orig
  series lhs_fruits = lhs_fruits_pool_orig
  series lhs_vegetables = lhs_vegetables_pool_orig
  series lhs_other = lhs_other_pool_orig
  series lhs_sweets = lhs_sweets_pool_orig
  series lhs_beverages = lhs_beverages_pool_orig


  '===========================================================
  ' TEST 2: SYMMETRY + HOMOGENEITY POOLING TEST (BOOTSTRAP)
  '===========================================================

  ' 11.2.1: Create and estimate symmetry system with unique name
  %sys_s = "Sys_BT_S_" + %seg_suff
  system {%sys_s}

  {%sys_s}.append lhs_staples    = c(1)  + c(11)*logQ + c(101)*ln_staples_p    + c(102)*ln_meat_p       + c(103)*ln_fish_p       + c(104)*ln_milk_p       + c(105)*ln_oils_p       + c(106)*ln_fruits_p     + c(107)*ln_vegetables_p + c(108)*ln_other_p      + c(109)*ln_sweets_p     + c(110)*ln_beverages_p  - (c(101)+c(102)+c(103)+c(104)+c(105)+c(106)+c(107)+c(108)+c(109)+c(110))*ln_alcohol_p
  {%sys_s}.append lhs_meat       = c(2)  + c(12)*logQ + c(102)*ln_staples_p    + c(111)*ln_meat_p       + c(112)*ln_fish_p       + c(113)*ln_milk_p       + c(114)*ln_oils_p       + c(115)*ln_fruits_p     + c(116)*ln_vegetables_p + c(117)*ln_other_p      + c(118)*ln_sweets_p     + c(119)*ln_beverages_p  - (c(102)+c(111)+c(112)+c(113)+c(114)+c(115)+c(116)+c(117)+c(118)+c(119))*ln_alcohol_p
  {%sys_s}.append lhs_fish       = c(3)  + c(13)*logQ + c(103)*ln_staples_p    + c(112)*ln_meat_p       + c(120)*ln_fish_p       + c(121)*ln_milk_p       + c(122)*ln_oils_p       + c(123)*ln_fruits_p     + c(124)*ln_vegetables_p + c(125)*ln_other_p      + c(126)*ln_sweets_p     + c(127)*ln_beverages_p  - (c(103)+c(112)+c(120)+c(121)+c(122)+c(123)+c(124)+c(125)+c(126)+c(127))*ln_alcohol_p
  {%sys_s}.append lhs_milk       = c(4)  + c(14)*logQ + c(104)*ln_staples_p    + c(113)*ln_meat_p       + c(121)*ln_fish_p       + c(128)*ln_milk_p       + c(129)*ln_oils_p       + c(130)*ln_fruits_p     + c(131)*ln_vegetables_p + c(132)*ln_other_p      + c(133)*ln_sweets_p     + c(134)*ln_beverages_p  - (c(104)+c(113)+c(121)+c(128)+c(129)+c(130)+c(131)+c(132)+c(133)+c(134))*ln_alcohol_p
  {%sys_s}.append lhs_oils       = c(5)  + c(15)*logQ + c(105)*ln_staples_p    + c(114)*ln_meat_p       + c(122)*ln_fish_p       + c(129)*ln_milk_p       + c(135)*ln_oils_p       + c(136)*ln_fruits_p     + c(137)*ln_vegetables_p + c(138)*ln_other_p      + c(139)*ln_sweets_p     + c(140)*ln_beverages_p  - (c(105)+c(114)+c(122)+c(129)+c(135)+c(136)+c(137)+c(138)+c(139)+c(140))*ln_alcohol_p
  {%sys_s}.append lhs_fruits     = c(6)  + c(16)*logQ + c(106)*ln_staples_p    + c(115)*ln_meat_p       + c(123)*ln_fish_p       + c(130)*ln_milk_p       + c(136)*ln_oils_p       + c(141)*ln_fruits_p     + c(142)*ln_vegetables_p + c(143)*ln_other_p      + c(144)*ln_sweets_p     + c(145)*ln_beverages_p  - (c(106)+c(115)+c(123)+c(130)+c(136)+c(141)+c(142)+c(143)+c(144)+c(145))*ln_alcohol_p
  {%sys_s}.append lhs_vegetables = c(7)  + c(17)*logQ + c(107)*ln_staples_p    + c(116)*ln_meat_p       + c(124)*ln_fish_p       + c(131)*ln_milk_p       + c(137)*ln_oils_p       + c(142)*ln_fruits_p     + c(146)*ln_vegetables_p + c(147)*ln_other_p      + c(148)*ln_sweets_p     + c(149)*ln_beverages_p  - (c(107)+c(116)+c(124)+c(131)+c(137)+c(142)+c(146)+c(147)+c(148)+c(149))*ln_alcohol_p
  {%sys_s}.append lhs_other      = c(8)  + c(18)*logQ + c(108)*ln_staples_p    + c(117)*ln_meat_p       + c(125)*ln_fish_p       + c(132)*ln_milk_p       + c(138)*ln_oils_p       + c(143)*ln_fruits_p     + c(147)*ln_vegetables_p + c(150)*ln_other_p      + c(151)*ln_sweets_p     + c(152)*ln_beverages_p  - (c(108)+c(117)+c(125)+c(132)+c(138)+c(143)+c(147)+c(150)+c(151)+c(152))*ln_alcohol_p
  {%sys_s}.append lhs_sweets     = c(9)  + c(19)*logQ + c(109)*ln_staples_p    + c(118)*ln_meat_p       + c(126)*ln_fish_p       + c(133)*ln_milk_p       + c(139)*ln_oils_p       + c(144)*ln_fruits_p     + c(148)*ln_vegetables_p + c(151)*ln_other_p      + c(153)*ln_sweets_p     + c(154)*ln_beverages_p  - (c(109)+c(118)+c(126)+c(133)+c(139)+c(144)+c(148)+c(151)+c(153)+c(154))*ln_alcohol_p
  {%sys_s}.append lhs_beverages  = c(10) + c(20)*logQ + c(110)*ln_staples_p    + c(119)*ln_meat_p       + c(127)*ln_fish_p       + c(134)*ln_milk_p       + c(140)*ln_oils_p       + c(145)*ln_fruits_p     + c(149)*ln_vegetables_p + c(152)*ln_other_p      + c(154)*ln_sweets_p     + c(155)*ln_beverages_p  - (c(110)+c(119)+c(127)+c(134)+c(140)+c(145)+c(149)+c(152)+c(154)+c(155))*ln_alcohol_p

  ' Estimate on pooled sample and extract residuals
  smpl {%samp_both}
  {%sys_s}.sur
  {%sys_s}.fiml
  {%sys_s}.makeresids res_s1 res_s2 res_s3 res_s4 res_s5 res_s6 res_s7 res_s8 res_s9 res_s10

  series fit_s1 = lhs_staples - res_s1
  series fit_s2 = lhs_meat - res_s2
  series fit_s3 = lhs_fish - res_s3
  series fit_s4 = lhs_milk - res_s4
  series fit_s5 = lhs_oils - res_s5
  series fit_s6 = lhs_fruits - res_s6
  series fit_s7 = lhs_vegetables - res_s7
  series fit_s8 = lhs_other - res_s8
  series fit_s9 = lhs_sweets - res_s9
  series fit_s10 = lhs_beverages - res_s10

  ' Get observed LR statistic
  smpl {%samp_2017}
  {%sys_s}.sur(noprint)
  {%sys_s}.fiml(noprint)
  scalar logL_s_2017_obs = {%sys_s}.@logl

  smpl {%samp_2021}
  {%sys_s}.sur(noprint)
  {%sys_s}.fiml(noprint)
  scalar logL_s_2021_obs = {%sys_s}.@logl

  smpl {%samp_both}
  {%sys_s}.sur(noprint)
  {%sys_s}.fiml(noprint)
  scalar logL_s_both_obs = {%sys_s}.@logl

  scalar LR_obs_s = 2 * ((logL_s_2017_obs + logL_s_2021_obs) - logL_s_both_obs)

  ' Bootstrap loop
  vector(!nboot_pool) LR_boot_s
  rndseed !seed_pool

  for !b = 1 to !nboot_pool
    series v_bt = 2*(rnd>0.5) - 1

    series lhs_staples = fit_s1 + res_s1*v_bt
    series lhs_meat = fit_s2 + res_s2*v_bt
    series lhs_fish = fit_s3 + res_s3*v_bt
    series lhs_milk = fit_s4 + res_s4*v_bt
    series lhs_oils = fit_s5 + res_s5*v_bt
    series lhs_fruits = fit_s6 + res_s6*v_bt
    series lhs_vegetables = fit_s7 + res_s7*v_bt
    series lhs_other = fit_s8 + res_s8*v_bt
    series lhs_sweets = fit_s9 + res_s9*v_bt
    series lhs_beverages = fit_s10 + res_s10*v_bt

    smpl {%samp_2017}
    {%sys_s}.sur(noprint)
    {%sys_s}.fiml(noprint)
    scalar logL_s_2017_b = {%sys_s}.@logl

    smpl {%samp_2021}
    {%sys_s}.sur(noprint)
    {%sys_s}.fiml(noprint)
    scalar logL_s_2021_b = {%sys_s}.@logl

    smpl {%samp_both}
    {%sys_s}.sur(noprint)
    {%sys_s}.fiml(noprint)
    scalar logL_s_both_b = {%sys_s}.@logl

    LR_boot_s(!b) = 2 * ((logL_s_2017_b + logL_s_2021_b) - logL_s_both_b)
  next

  ' Compute p-value and critical values
  scalar count_s = 0
  for !b = 1 to !nboot_pool
    if LR_boot_s(!b) >= LR_obs_s then
      count_s = count_s + 1
    endif
  next
  scalar pval_s = count_s / !nboot_pool

  vector(!nboot_pool) LR_sort_s = @sort(LR_boot_s)
  scalar cv90_s = LR_sort_s(@round(0.90*!nboot_pool))
  scalar cv95_s = LR_sort_s(@round(0.95*!nboot_pool))
  scalar cv99_s = LR_sort_s(@round(0.99*!nboot_pool))

  ' Restore data
  series lhs_staples = lhs_staples_pool_orig
  series lhs_meat = lhs_meat_pool_orig
  series lhs_fish = lhs_fish_pool_orig
  series lhs_milk = lhs_milk_pool_orig
  series lhs_oils = lhs_oils_pool_orig
  series lhs_fruits = lhs_fruits_pool_orig
  series lhs_vegetables = lhs_vegetables_pool_orig
  series lhs_other = lhs_other_pool_orig
  series lhs_sweets = lhs_sweets_pool_orig
  series lhs_beverages = lhs_beverages_pool_orig


  '===========================================================
  ' TEST 3: PREFERENCE INDEPENDENCE POOLING TEST (BOOTSTRAP)
  '===========================================================

  ' 11.3.1: Create and estimate PI system with unique name
  ' PI model: pi_ij = phi * beta_i * beta_j (preference independence)
  %sys_p = "Sys_BT_P_" + %seg_suff
  system {%sys_p}

  ' PI specification: lhs_i = alpha_i + beta_i*logQ + phi*beta_i*(SUM_j beta_j * ln_p_j)
  ' Simplified: use c(21) as phi, c(11)-c(20) as beta_i
  {%sys_p}.append lhs_staples    = c(1)  + c(11)*logQ + c(21)*c(11)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
  {%sys_p}.append lhs_meat       = c(2)  + c(12)*logQ + c(21)*c(12)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
  {%sys_p}.append lhs_fish       = c(3)  + c(13)*logQ + c(21)*c(13)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
  {%sys_p}.append lhs_milk       = c(4)  + c(14)*logQ + c(21)*c(14)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
  {%sys_p}.append lhs_oils       = c(5)  + c(15)*logQ + c(21)*c(15)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
  {%sys_p}.append lhs_fruits     = c(6)  + c(16)*logQ + c(21)*c(16)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
  {%sys_p}.append lhs_vegetables = c(7)  + c(17)*logQ + c(21)*c(17)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
  {%sys_p}.append lhs_other      = c(8)  + c(18)*logQ + c(21)*c(18)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
  {%sys_p}.append lhs_sweets     = c(9)  + c(19)*logQ + c(21)*c(19)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
  {%sys_p}.append lhs_beverages  = c(10) + c(20)*logQ + c(21)*c(20)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)

  ' Estimate on pooled sample and extract residuals
  smpl {%samp_both}
  {%sys_p}.fiml
  {%sys_p}.makeresids res_p1 res_p2 res_p3 res_p4 res_p5 res_p6 res_p7 res_p8 res_p9 res_p10

  series fit_p1 = lhs_staples - res_p1
  series fit_p2 = lhs_meat - res_p2
  series fit_p3 = lhs_fish - res_p3
  series fit_p4 = lhs_milk - res_p4
  series fit_p5 = lhs_oils - res_p5
  series fit_p6 = lhs_fruits - res_p6
  series fit_p7 = lhs_vegetables - res_p7
  series fit_p8 = lhs_other - res_p8
  series fit_p9 = lhs_sweets - res_p9
  series fit_p10 = lhs_beverages - res_p10

  ' Get observed LR statistic
  smpl {%samp_2017}
  {%sys_p}.fiml(noprint)
  scalar logL_p_2017_obs = {%sys_p}.@logl

  smpl {%samp_2021}
  {%sys_p}.fiml(noprint)
  scalar logL_p_2021_obs = {%sys_p}.@logl

  smpl {%samp_both}
  {%sys_p}.fiml(noprint)
  scalar logL_p_both_obs = {%sys_p}.@logl

  scalar LR_obs_p = 2 * ((logL_p_2017_obs + logL_p_2021_obs) - logL_p_both_obs)

  ' Bootstrap loop
  vector(!nboot_pool) LR_boot_p
  rndseed !seed_pool

  for !b = 1 to !nboot_pool
    series v_bt = 2*(rnd>0.5) - 1

    series lhs_staples = fit_p1 + res_p1*v_bt
    series lhs_meat = fit_p2 + res_p2*v_bt
    series lhs_fish = fit_p3 + res_p3*v_bt
    series lhs_milk = fit_p4 + res_p4*v_bt
    series lhs_oils = fit_p5 + res_p5*v_bt
    series lhs_fruits = fit_p6 + res_p6*v_bt
    series lhs_vegetables = fit_p7 + res_p7*v_bt
    series lhs_other = fit_p8 + res_p8*v_bt
    series lhs_sweets = fit_p9 + res_p9*v_bt
    series lhs_beverages = fit_p10 + res_p10*v_bt

    smpl {%samp_2017}
    {%sys_p}.fiml(noprint)
    scalar logL_p_2017_b = {%sys_p}.@logl

    smpl {%samp_2021}
    {%sys_p}.fiml(noprint)
    scalar logL_p_2021_b = {%sys_p}.@logl

    smpl {%samp_both}
    {%sys_p}.fiml(noprint)
    scalar logL_p_both_b = {%sys_p}.@logl

    LR_boot_p(!b) = 2 * ((logL_p_2017_b + logL_p_2021_b) - logL_p_both_b)
  next

  ' Compute p-value and critical values
  scalar count_p = 0
  for !b = 1 to !nboot_pool
    if LR_boot_p(!b) >= LR_obs_p then
      count_p = count_p + 1
    endif
  next
  scalar pval_p = count_p / !nboot_pool

  vector(!nboot_pool) LR_sort_p = @sort(LR_boot_p)
  scalar cv90_p = LR_sort_p(@round(0.90*!nboot_pool))
  scalar cv95_p = LR_sort_p(@round(0.95*!nboot_pool))
  scalar cv99_p = LR_sort_p(@round(0.99*!nboot_pool))

  ' Restore data
  series lhs_staples = lhs_staples_pool_orig
  series lhs_meat = lhs_meat_pool_orig
  series lhs_fish = lhs_fish_pool_orig
  series lhs_milk = lhs_milk_pool_orig
  series lhs_oils = lhs_oils_pool_orig
  series lhs_fruits = lhs_fruits_pool_orig
  series lhs_vegetables = lhs_vegetables_pool_orig
  series lhs_other = lhs_other_pool_orig
  series lhs_sweets = lhs_sweets_pool_orig
  series lhs_beverages = lhs_beverages_pool_orig


  '===========================================================
  ' TEST 4: NO-PRICE EFFECT POOLING TEST (BOOTSTRAP)
  '===========================================================

  ' 11.4.1: Create and estimate no-price system with unique name
  %sys_n = "Sys_BT_N_" + %seg_suff
  system {%sys_n}

  {%sys_n}.append lhs_staples = c(1) + c(11)*logQ
  {%sys_n}.append lhs_meat = c(2) + c(12)*logQ
  {%sys_n}.append lhs_fish = c(3) + c(13)*logQ
  {%sys_n}.append lhs_milk = c(4) + c(14)*logQ
  {%sys_n}.append lhs_oils = c(5) + c(15)*logQ
  {%sys_n}.append lhs_fruits = c(6) + c(16)*logQ
  {%sys_n}.append lhs_vegetables = c(7) + c(17)*logQ
  {%sys_n}.append lhs_other = c(8) + c(18)*logQ
  {%sys_n}.append lhs_sweets = c(9) + c(19)*logQ
  {%sys_n}.append lhs_beverages = c(10) + c(20)*logQ

  ' Estimate on pooled sample and extract residuals
  smpl {%samp_both}
  {%sys_n}.sur
  {%sys_n}.fiml
  {%sys_n}.makeresids res_n1 res_n2 res_n3 res_n4 res_n5 res_n6 res_n7 res_n8 res_n9 res_n10

  series fit_n1 = lhs_staples - res_n1
  series fit_n2 = lhs_meat - res_n2
  series fit_n3 = lhs_fish - res_n3
  series fit_n4 = lhs_milk - res_n4
  series fit_n5 = lhs_oils - res_n5
  series fit_n6 = lhs_fruits - res_n6
  series fit_n7 = lhs_vegetables - res_n7
  series fit_n8 = lhs_other - res_n8
  series fit_n9 = lhs_sweets - res_n9
  series fit_n10 = lhs_beverages - res_n10

  ' Get observed LR statistic
  smpl {%samp_2017}
  {%sys_n}.sur(noprint)
  {%sys_n}.fiml(noprint)
  scalar logL_n_2017_obs = {%sys_n}.@logl

  smpl {%samp_2021}
  {%sys_n}.sur(noprint)
  {%sys_n}.fiml(noprint)
  scalar logL_n_2021_obs = {%sys_n}.@logl

  smpl {%samp_both}
  {%sys_n}.sur(noprint)
  {%sys_n}.fiml(noprint)
  scalar logL_n_both_obs = {%sys_n}.@logl

  scalar LR_obs_n = 2 * ((logL_n_2017_obs + logL_n_2021_obs) - logL_n_both_obs)

  ' Bootstrap loop
  vector(!nboot_pool) LR_boot_n
  rndseed !seed_pool

  for !b = 1 to !nboot_pool
    series v_bt = 2*(rnd>0.5) - 1

    series lhs_staples = fit_n1 + res_n1*v_bt
    series lhs_meat = fit_n2 + res_n2*v_bt
    series lhs_fish = fit_n3 + res_n3*v_bt
    series lhs_milk = fit_n4 + res_n4*v_bt
    series lhs_oils = fit_n5 + res_n5*v_bt
    series lhs_fruits = fit_n6 + res_n6*v_bt
    series lhs_vegetables = fit_n7 + res_n7*v_bt
    series lhs_other = fit_n8 + res_n8*v_bt
    series lhs_sweets = fit_n9 + res_n9*v_bt
    series lhs_beverages = fit_n10 + res_n10*v_bt

    smpl {%samp_2017}
    {%sys_n}.sur(noprint)
    {%sys_n}.fiml(noprint)
    scalar logL_n_2017_b = {%sys_n}.@logl

    smpl {%samp_2021}
    {%sys_n}.sur(noprint)
    {%sys_n}.fiml(noprint)
    scalar logL_n_2021_b = {%sys_n}.@logl

    smpl {%samp_both}
    {%sys_n}.sur(noprint)
    {%sys_n}.fiml(noprint)
    scalar logL_n_both_b = {%sys_n}.@logl

    LR_boot_n(!b) = 2 * ((logL_n_2017_b + logL_n_2021_b) - logL_n_both_b)
  next

  ' Compute p-value and critical values
  scalar count_n = 0
  for !b = 1 to !nboot_pool
    if LR_boot_n(!b) >= LR_obs_n then
      count_n = count_n + 1
    endif
  next
  scalar pval_n = count_n / !nboot_pool

  vector(!nboot_pool) LR_sort_n = @sort(LR_boot_n)
  scalar cv90_n = LR_sort_n(@round(0.90*!nboot_pool))
  scalar cv95_n = LR_sort_n(@round(0.95*!nboot_pool))
  scalar cv99_n = LR_sort_n(@round(0.99*!nboot_pool))

  ' Restore data
  series lhs_staples = lhs_staples_pool_orig
  series lhs_meat = lhs_meat_pool_orig
  series lhs_fish = lhs_fish_pool_orig
  series lhs_milk = lhs_milk_pool_orig
  series lhs_oils = lhs_oils_pool_orig
  series lhs_fruits = lhs_fruits_pool_orig
  series lhs_vegetables = lhs_vegetables_pool_orig
  series lhs_other = lhs_other_pool_orig
  series lhs_sweets = lhs_sweets_pool_orig
  series lhs_beverages = lhs_beverages_pool_orig


  '-----------------------------------------------------------
  ' CREATE BOOTSTRAP POOLING TEST RESULTS TABLE FOR THIS SEGMENT
  '-----------------------------------------------------------

  table {%tbl_name}

  {%tbl_name}(1,1) = "Bootstrap Pooling Test: Can 2017 and 2021 Data Be Combined?"
  {%tbl_name}(1,2) = %seg_label
  {%tbl_name}(2,1) = "Null Hypothesis: Structural parameters are stable across years (pooling is valid)"
  {%tbl_name}(3,1) = " "

  {%tbl_name}(4,1) = "Model"
  {%tbl_name}(4,2) = "LR Statistic"
  {%tbl_name}(4,3) = "df"
  {%tbl_name}(4,4) = "p-value"
  {%tbl_name}(4,5) = "90% CV"
  {%tbl_name}(4,6) = "95% CV"
  {%tbl_name}(4,7) = "99% CV"
  {%tbl_name}(4,8) = "Decision"

  !row = 5

  ' Row 1: Homogeneity
  {%tbl_name}(!row, 1) = "Homogeneity"
  {%tbl_name}(!row, 2) = @str(LR_obs_h, "f.2")
  {%tbl_name}(!row, 3) = "110"
  {%tbl_name}(!row, 4) = @str(pval_h, "f.3")
  {%tbl_name}(!row, 5) = @str(cv90_h, "f.2")
  {%tbl_name}(!row, 6) = @str(cv95_h, "f.2")
  {%tbl_name}(!row, 7) = @str(cv99_h, "f.2")
  if pval_h < 0.05 then
    {%tbl_name}(!row, 8) = "Reject Pooling"
  else
    {%tbl_name}(!row, 8) = "Accept Pooling"
  endif
  !row = !row + 1

  ' Row 2: Symmetry + Homogeneity
  {%tbl_name}(!row, 1) = "Symmetry + Homogeneity"
  {%tbl_name}(!row, 2) = @str(LR_obs_s, "f.2")
  {%tbl_name}(!row, 3) = "65"
  {%tbl_name}(!row, 4) = @str(pval_s, "f.3")
  {%tbl_name}(!row, 5) = @str(cv90_s, "f.2")
  {%tbl_name}(!row, 6) = @str(cv95_s, "f.2")
  {%tbl_name}(!row, 7) = @str(cv99_s, "f.2")
  if pval_s < 0.05 then
    {%tbl_name}(!row, 8) = "Reject Pooling"
  else
    {%tbl_name}(!row, 8) = "Accept Pooling"
  endif
  !row = !row + 1

  ' Row 3: Preference Independence
  {%tbl_name}(!row, 1) = "Preference Independence"
  {%tbl_name}(!row, 2) = @str(LR_obs_p, "f.2")
  {%tbl_name}(!row, 3) = "21"
  {%tbl_name}(!row, 4) = @str(pval_p, "f.3")
  {%tbl_name}(!row, 5) = @str(cv90_p, "f.2")
  {%tbl_name}(!row, 6) = @str(cv95_p, "f.2")
  {%tbl_name}(!row, 7) = @str(cv99_p, "f.2")
  if pval_p < 0.05 then
    {%tbl_name}(!row, 8) = "Reject Pooling"
  else
    {%tbl_name}(!row, 8) = "Accept Pooling"
  endif
  !row = !row + 1

  ' Row 4: No-Price Effect
  {%tbl_name}(!row, 1) = "No-Price Effect"
  {%tbl_name}(!row, 2) = @str(LR_obs_n, "f.2")
  {%tbl_name}(!row, 3) = "20"
  {%tbl_name}(!row, 4) = @str(pval_n, "f.3")
  {%tbl_name}(!row, 5) = @str(cv90_n, "f.2")
  {%tbl_name}(!row, 6) = @str(cv95_n, "f.2")
  {%tbl_name}(!row, 7) = @str(cv99_n, "f.2")
  if pval_n < 0.05 then
    {%tbl_name}(!row, 8) = "Reject Pooling"
  else
    {%tbl_name}(!row, 8) = "Accept Pooling"
  endif
  !row = !row + 1

  ' Blank row
  !row = !row + 1

  ' Footnotes
  {%tbl_name}(!row, 1) = "Note: Wild residual bootstrap with " + @str(!nboot_pool) + " replications"
  !row = !row + 1
  {%tbl_name}(!row, 1) = "LR statistic = 2 × [(logL_2017 + logL_2021) - logL_pooled]"
  !row = !row + 1
  {%tbl_name}(!row, 1) = "p-value = proportion of bootstrap LR statistics >= observed LR"
  !row = !row + 1
  {%tbl_name}(!row, 1) = "If p-value < 0.05: Reject pooling (structural change between years)"
  !row = !row + 1
  {%tbl_name}(!row, 1) = "If p-value >= 0.05: Accept pooling (parameters stable across years)"

  show {%tbl_name}

next  ' End segment loop

' Restore pooled sample for subsequent analysis
smpl @all if year=2017 or year=2021


'===========================================================
' SECTION 12: LOW vs HIGH EXPENDITURE POOLING TEST (BOOTSTRAP)
'===========================================================
' Bootstrap test for whether Low Expenditure (Q1&Q2) and High Expenditure (Q3&Q4)
' data can be pooled together.
'
' Sample: 2017-2021 pooled data only
'
' Method: Wild residual bootstrap for likelihood ratio statistics
'   LR = 2 × [(logL_low + logL_high) - logL_all]
'
' Null Hypothesis: Structural parameters are the same for low and high
'                  expenditure countries (pooling is valid)
'
' Tests included:
'   1. Homogeneity
'   2. Symmetry + Homogeneity
'   3. Preference Independence
'   4. No-Price Effect
'===========================================================

!nboot_lh = nboot_run  ' Number of bootstrap replications
!seed_lh = 54321

' Define sample conditions
%samp_low = "@all if (year=2017 or year=2021) and (quart_exppercapppp=""Q1"" or quart_exppercapppp=""Q2"")"
%samp_high = "@all if (year=2017 or year=2021) and (quart_exppercapppp=""Q3"" or quart_exppercapppp=""Q4"")"
%samp_all = "@all if year=2017 or year=2021"

' Backup original LHS
series lhs_staples_lh_orig = lhs_staples
series lhs_meat_lh_orig = lhs_meat
series lhs_fish_lh_orig = lhs_fish
series lhs_milk_lh_orig = lhs_milk
series lhs_oils_lh_orig = lhs_oils
series lhs_fruits_lh_orig = lhs_fruits
series lhs_vegetables_lh_orig = lhs_vegetables
series lhs_other_lh_orig = lhs_other
series lhs_sweets_lh_orig = lhs_sweets
series lhs_beverages_lh_orig = lhs_beverages


'===========================================================
' TEST 1: HOMOGENEITY (LOW vs HIGH POOLING)
'===========================================================

' 12.1.1: Create and estimate homogeneity system
system Sys_LH_H

Sys_LH_H.append lhs_staples = c(1) + c(11)*logQ + c(101)*ln_staples_p + c(102)*ln_meat_p + c(103)*ln_fish_p + c(104)*ln_milk_p + c(105)*ln_oils_p + c(106)*ln_fruits_p + c(107)*ln_vegetables_p + c(108)*ln_other_p + c(109)*ln_sweets_p + c(110)*ln_beverages_p - (c(101)+c(102)+c(103)+c(104)+c(105)+c(106)+c(107)+c(108)+c(109)+c(110))*ln_alcohol_p
Sys_LH_H.append lhs_meat = c(2) + c(12)*logQ + c(111)*ln_staples_p + c(112)*ln_meat_p + c(113)*ln_fish_p + c(114)*ln_milk_p + c(115)*ln_oils_p + c(116)*ln_fruits_p + c(117)*ln_vegetables_p + c(118)*ln_other_p + c(119)*ln_sweets_p + c(120)*ln_beverages_p - (c(111)+c(112)+c(113)+c(114)+c(115)+c(116)+c(117)+c(118)+c(119)+c(120))*ln_alcohol_p
Sys_LH_H.append lhs_fish = c(3) + c(13)*logQ + c(121)*ln_staples_p + c(122)*ln_meat_p + c(123)*ln_fish_p + c(124)*ln_milk_p + c(125)*ln_oils_p + c(126)*ln_fruits_p + c(127)*ln_vegetables_p + c(128)*ln_other_p + c(129)*ln_sweets_p + c(130)*ln_beverages_p - (c(121)+c(122)+c(123)+c(124)+c(125)+c(126)+c(127)+c(128)+c(129)+c(130))*ln_alcohol_p
Sys_LH_H.append lhs_milk = c(4) + c(14)*logQ + c(131)*ln_staples_p + c(132)*ln_meat_p + c(133)*ln_fish_p + c(134)*ln_milk_p + c(135)*ln_oils_p + c(136)*ln_fruits_p + c(137)*ln_vegetables_p + c(138)*ln_other_p + c(139)*ln_sweets_p + c(140)*ln_beverages_p - (c(131)+c(132)+c(133)+c(134)+c(135)+c(136)+c(137)+c(138)+c(139)+c(140))*ln_alcohol_p
Sys_LH_H.append lhs_oils = c(5) + c(15)*logQ + c(141)*ln_staples_p + c(142)*ln_meat_p + c(143)*ln_fish_p + c(144)*ln_milk_p + c(145)*ln_oils_p + c(146)*ln_fruits_p + c(147)*ln_vegetables_p + c(148)*ln_other_p + c(149)*ln_sweets_p + c(150)*ln_beverages_p - (c(141)+c(142)+c(143)+c(144)+c(145)+c(146)+c(147)+c(148)+c(149)+c(150))*ln_alcohol_p
Sys_LH_H.append lhs_fruits = c(6) + c(16)*logQ + c(151)*ln_staples_p + c(152)*ln_meat_p + c(153)*ln_fish_p + c(154)*ln_milk_p + c(155)*ln_oils_p + c(156)*ln_fruits_p + c(157)*ln_vegetables_p + c(158)*ln_other_p + c(159)*ln_sweets_p + c(160)*ln_beverages_p - (c(151)+c(152)+c(153)+c(154)+c(155)+c(156)+c(157)+c(158)+c(159)+c(160))*ln_alcohol_p
Sys_LH_H.append lhs_vegetables = c(7) + c(17)*logQ + c(161)*ln_staples_p + c(162)*ln_meat_p + c(163)*ln_fish_p + c(164)*ln_milk_p + c(165)*ln_oils_p + c(166)*ln_fruits_p + c(167)*ln_vegetables_p + c(168)*ln_other_p + c(169)*ln_sweets_p + c(170)*ln_beverages_p - (c(161)+c(162)+c(163)+c(164)+c(165)+c(166)+c(167)+c(168)+c(169)+c(170))*ln_alcohol_p
Sys_LH_H.append lhs_other = c(8) + c(18)*logQ + c(171)*ln_staples_p + c(172)*ln_meat_p + c(173)*ln_fish_p + c(174)*ln_milk_p + c(175)*ln_oils_p + c(176)*ln_fruits_p + c(177)*ln_vegetables_p + c(178)*ln_other_p + c(179)*ln_sweets_p + c(180)*ln_beverages_p - (c(171)+c(172)+c(173)+c(174)+c(175)+c(176)+c(177)+c(178)+c(179)+c(180))*ln_alcohol_p
Sys_LH_H.append lhs_sweets = c(9) + c(19)*logQ + c(181)*ln_staples_p + c(182)*ln_meat_p + c(183)*ln_fish_p + c(184)*ln_milk_p + c(185)*ln_oils_p + c(186)*ln_fruits_p + c(187)*ln_vegetables_p + c(188)*ln_other_p + c(189)*ln_sweets_p + c(190)*ln_beverages_p - (c(181)+c(182)+c(183)+c(184)+c(185)+c(186)+c(187)+c(188)+c(189)+c(190))*ln_alcohol_p
Sys_LH_H.append lhs_beverages = c(10) + c(20)*logQ + c(191)*ln_staples_p + c(192)*ln_meat_p + c(193)*ln_fish_p + c(194)*ln_milk_p + c(195)*ln_oils_p + c(196)*ln_fruits_p + c(197)*ln_vegetables_p + c(198)*ln_other_p + c(199)*ln_sweets_p + c(200)*ln_beverages_p - (c(191)+c(192)+c(193)+c(194)+c(195)+c(196)+c(197)+c(198)+c(199)+c(200))*ln_alcohol_p

' Estimate on all sample and extract residuals
smpl {%samp_all}
Sys_LH_H.sur
Sys_LH_H.fiml
Sys_LH_H.makeresids res_lh_h1 res_lh_h2 res_lh_h3 res_lh_h4 res_lh_h5 res_lh_h6 res_lh_h7 res_lh_h8 res_lh_h9 res_lh_h10

series fit_lh_h1 = lhs_staples - res_lh_h1
series fit_lh_h2 = lhs_meat - res_lh_h2
series fit_lh_h3 = lhs_fish - res_lh_h3
series fit_lh_h4 = lhs_milk - res_lh_h4
series fit_lh_h5 = lhs_oils - res_lh_h5
series fit_lh_h6 = lhs_fruits - res_lh_h6
series fit_lh_h7 = lhs_vegetables - res_lh_h7
series fit_lh_h8 = lhs_other - res_lh_h8
series fit_lh_h9 = lhs_sweets - res_lh_h9
series fit_lh_h10 = lhs_beverages - res_lh_h10

' Get observed LR statistic
smpl {%samp_low}
Sys_LH_H.sur(noprint)
Sys_LH_H.fiml(noprint)
scalar logL_lh_h_low_obs = Sys_LH_H.@logl

smpl {%samp_high}
Sys_LH_H.sur(noprint)
Sys_LH_H.fiml(noprint)
scalar logL_lh_h_high_obs = Sys_LH_H.@logl

smpl {%samp_all}
Sys_LH_H.sur(noprint)
Sys_LH_H.fiml(noprint)
scalar logL_lh_h_all_obs = Sys_LH_H.@logl

scalar LR_obs_lh_h = 2 * ((logL_lh_h_low_obs + logL_lh_h_high_obs) - logL_lh_h_all_obs)

' Bootstrap loop
vector(!nboot_lh) LR_boot_lh_h
rndseed !seed_lh

for !b = 1 to !nboot_lh
  series v_lh = 2*(rnd>0.5) - 1

  series lhs_staples = fit_lh_h1 + res_lh_h1*v_lh
  series lhs_meat = fit_lh_h2 + res_lh_h2*v_lh
  series lhs_fish = fit_lh_h3 + res_lh_h3*v_lh
  series lhs_milk = fit_lh_h4 + res_lh_h4*v_lh
  series lhs_oils = fit_lh_h5 + res_lh_h5*v_lh
  series lhs_fruits = fit_lh_h6 + res_lh_h6*v_lh
  series lhs_vegetables = fit_lh_h7 + res_lh_h7*v_lh
  series lhs_other = fit_lh_h8 + res_lh_h8*v_lh
  series lhs_sweets = fit_lh_h9 + res_lh_h9*v_lh
  series lhs_beverages = fit_lh_h10 + res_lh_h10*v_lh

  smpl {%samp_low}
  Sys_LH_H.sur(noprint)
  Sys_LH_H.fiml(noprint)
  scalar logL_lh_h_low_b = Sys_LH_H.@logl

  smpl {%samp_high}
  Sys_LH_H.sur(noprint)
  Sys_LH_H.fiml(noprint)
  scalar logL_lh_h_high_b = Sys_LH_H.@logl

  smpl {%samp_all}
  Sys_LH_H.sur(noprint)
  Sys_LH_H.fiml(noprint)
  scalar logL_lh_h_all_b = Sys_LH_H.@logl

  LR_boot_lh_h(!b) = 2 * ((logL_lh_h_low_b + logL_lh_h_high_b) - logL_lh_h_all_b)
next

' Compute p-value and critical values
scalar count_lh_h = 0
for !b = 1 to !nboot_lh
  if LR_boot_lh_h(!b) >= LR_obs_lh_h then
    count_lh_h = count_lh_h + 1
  endif
next
scalar pval_lh_h = count_lh_h / !nboot_lh

vector(!nboot_lh) LR_sort_lh_h = @sort(LR_boot_lh_h)
scalar cv90_lh_h = LR_sort_lh_h(@round(0.90*!nboot_lh))
scalar cv95_lh_h = LR_sort_lh_h(@round(0.95*!nboot_lh))
scalar cv99_lh_h = LR_sort_lh_h(@round(0.99*!nboot_lh))

' Restore data
series lhs_staples = lhs_staples_lh_orig
series lhs_meat = lhs_meat_lh_orig
series lhs_fish = lhs_fish_lh_orig
series lhs_milk = lhs_milk_lh_orig
series lhs_oils = lhs_oils_lh_orig
series lhs_fruits = lhs_fruits_lh_orig
series lhs_vegetables = lhs_vegetables_lh_orig
series lhs_other = lhs_other_lh_orig
series lhs_sweets = lhs_sweets_lh_orig
series lhs_beverages = lhs_beverages_lh_orig


'===========================================================
' TEST 2: SYMMETRY + HOMOGENEITY (LOW vs HIGH POOLING)
'===========================================================

' 12.2.1: Create and estimate symmetry system
system Sys_LH_S

Sys_LH_S.append lhs_staples    = c(1)  + c(11)*logQ + c(101)*ln_staples_p    + c(102)*ln_meat_p       + c(103)*ln_fish_p       + c(104)*ln_milk_p       + c(105)*ln_oils_p       + c(106)*ln_fruits_p     + c(107)*ln_vegetables_p + c(108)*ln_other_p      + c(109)*ln_sweets_p     + c(110)*ln_beverages_p  - (c(101)+c(102)+c(103)+c(104)+c(105)+c(106)+c(107)+c(108)+c(109)+c(110))*ln_alcohol_p
Sys_LH_S.append lhs_meat       = c(2)  + c(12)*logQ + c(102)*ln_staples_p    + c(111)*ln_meat_p       + c(112)*ln_fish_p       + c(113)*ln_milk_p       + c(114)*ln_oils_p       + c(115)*ln_fruits_p     + c(116)*ln_vegetables_p + c(117)*ln_other_p      + c(118)*ln_sweets_p     + c(119)*ln_beverages_p  - (c(102)+c(111)+c(112)+c(113)+c(114)+c(115)+c(116)+c(117)+c(118)+c(119))*ln_alcohol_p
Sys_LH_S.append lhs_fish       = c(3)  + c(13)*logQ + c(103)*ln_staples_p    + c(112)*ln_meat_p       + c(120)*ln_fish_p       + c(121)*ln_milk_p       + c(122)*ln_oils_p       + c(123)*ln_fruits_p     + c(124)*ln_vegetables_p + c(125)*ln_other_p      + c(126)*ln_sweets_p     + c(127)*ln_beverages_p  - (c(103)+c(112)+c(120)+c(121)+c(122)+c(123)+c(124)+c(125)+c(126)+c(127))*ln_alcohol_p
Sys_LH_S.append lhs_milk       = c(4)  + c(14)*logQ + c(104)*ln_staples_p    + c(113)*ln_meat_p       + c(121)*ln_fish_p       + c(128)*ln_milk_p       + c(129)*ln_oils_p       + c(130)*ln_fruits_p     + c(131)*ln_vegetables_p + c(132)*ln_other_p      + c(133)*ln_sweets_p     + c(134)*ln_beverages_p  - (c(104)+c(113)+c(121)+c(128)+c(129)+c(130)+c(131)+c(132)+c(133)+c(134))*ln_alcohol_p
Sys_LH_S.append lhs_oils       = c(5)  + c(15)*logQ + c(105)*ln_staples_p    + c(114)*ln_meat_p       + c(122)*ln_fish_p       + c(129)*ln_milk_p       + c(135)*ln_oils_p       + c(136)*ln_fruits_p     + c(137)*ln_vegetables_p + c(138)*ln_other_p      + c(139)*ln_sweets_p     + c(140)*ln_beverages_p  - (c(105)+c(114)+c(122)+c(129)+c(135)+c(136)+c(137)+c(138)+c(139)+c(140))*ln_alcohol_p
Sys_LH_S.append lhs_fruits     = c(6)  + c(16)*logQ + c(106)*ln_staples_p    + c(115)*ln_meat_p       + c(123)*ln_fish_p       + c(130)*ln_milk_p       + c(136)*ln_oils_p       + c(141)*ln_fruits_p     + c(142)*ln_vegetables_p + c(143)*ln_other_p      + c(144)*ln_sweets_p     + c(145)*ln_beverages_p  - (c(106)+c(115)+c(123)+c(130)+c(136)+c(141)+c(142)+c(143)+c(144)+c(145))*ln_alcohol_p
Sys_LH_S.append lhs_vegetables = c(7)  + c(17)*logQ + c(107)*ln_staples_p    + c(116)*ln_meat_p       + c(124)*ln_fish_p       + c(131)*ln_milk_p       + c(137)*ln_oils_p       + c(142)*ln_fruits_p     + c(146)*ln_vegetables_p + c(147)*ln_other_p      + c(148)*ln_sweets_p     + c(149)*ln_beverages_p  - (c(107)+c(116)+c(124)+c(131)+c(137)+c(142)+c(146)+c(147)+c(148)+c(149))*ln_alcohol_p
Sys_LH_S.append lhs_other      = c(8)  + c(18)*logQ + c(108)*ln_staples_p    + c(117)*ln_meat_p       + c(125)*ln_fish_p       + c(132)*ln_milk_p       + c(138)*ln_oils_p       + c(143)*ln_fruits_p     + c(147)*ln_vegetables_p + c(150)*ln_other_p      + c(151)*ln_sweets_p     + c(152)*ln_beverages_p  - (c(108)+c(117)+c(125)+c(132)+c(138)+c(143)+c(147)+c(150)+c(151)+c(152))*ln_alcohol_p
Sys_LH_S.append lhs_sweets     = c(9)  + c(19)*logQ + c(109)*ln_staples_p    + c(118)*ln_meat_p       + c(126)*ln_fish_p       + c(133)*ln_milk_p       + c(139)*ln_oils_p       + c(144)*ln_fruits_p     + c(148)*ln_vegetables_p + c(151)*ln_other_p      + c(153)*ln_sweets_p     + c(154)*ln_beverages_p  - (c(109)+c(118)+c(126)+c(133)+c(139)+c(144)+c(148)+c(151)+c(153)+c(154))*ln_alcohol_p
Sys_LH_S.append lhs_beverages  = c(10) + c(20)*logQ + c(110)*ln_staples_p    + c(119)*ln_meat_p       + c(127)*ln_fish_p       + c(134)*ln_milk_p       + c(140)*ln_oils_p       + c(145)*ln_fruits_p     + c(149)*ln_vegetables_p + c(152)*ln_other_p      + c(154)*ln_sweets_p     + c(155)*ln_beverages_p  - (c(110)+c(119)+c(127)+c(134)+c(140)+c(145)+c(149)+c(152)+c(154)+c(155))*ln_alcohol_p

' Estimate on all sample and extract residuals
smpl {%samp_all}
Sys_LH_S.sur
Sys_LH_S.fiml
Sys_LH_S.makeresids res_lh_s1 res_lh_s2 res_lh_s3 res_lh_s4 res_lh_s5 res_lh_s6 res_lh_s7 res_lh_s8 res_lh_s9 res_lh_s10

series fit_lh_s1 = lhs_staples - res_lh_s1
series fit_lh_s2 = lhs_meat - res_lh_s2
series fit_lh_s3 = lhs_fish - res_lh_s3
series fit_lh_s4 = lhs_milk - res_lh_s4
series fit_lh_s5 = lhs_oils - res_lh_s5
series fit_lh_s6 = lhs_fruits - res_lh_s6
series fit_lh_s7 = lhs_vegetables - res_lh_s7
series fit_lh_s8 = lhs_other - res_lh_s8
series fit_lh_s9 = lhs_sweets - res_lh_s9
series fit_lh_s10 = lhs_beverages - res_lh_s10

' Get observed LR statistic
smpl {%samp_low}
Sys_LH_S.sur(noprint)
Sys_LH_S.fiml(noprint)
scalar logL_lh_s_low_obs = Sys_LH_S.@logl

smpl {%samp_high}
Sys_LH_S.sur(noprint)
Sys_LH_S.fiml(noprint)
scalar logL_lh_s_high_obs = Sys_LH_S.@logl

smpl {%samp_all}
Sys_LH_S.sur(noprint)
Sys_LH_S.fiml(noprint)
scalar logL_lh_s_all_obs = Sys_LH_S.@logl

scalar LR_obs_lh_s = 2 * ((logL_lh_s_low_obs + logL_lh_s_high_obs) - logL_lh_s_all_obs)

' Bootstrap loop
vector(!nboot_lh) LR_boot_lh_s
rndseed !seed_lh

for !b = 1 to !nboot_lh
  series v_lh = 2*(rnd>0.5) - 1

  series lhs_staples = fit_lh_s1 + res_lh_s1*v_lh
  series lhs_meat = fit_lh_s2 + res_lh_s2*v_lh
  series lhs_fish = fit_lh_s3 + res_lh_s3*v_lh
  series lhs_milk = fit_lh_s4 + res_lh_s4*v_lh
  series lhs_oils = fit_lh_s5 + res_lh_s5*v_lh
  series lhs_fruits = fit_lh_s6 + res_lh_s6*v_lh
  series lhs_vegetables = fit_lh_s7 + res_lh_s7*v_lh
  series lhs_other = fit_lh_s8 + res_lh_s8*v_lh
  series lhs_sweets = fit_lh_s9 + res_lh_s9*v_lh
  series lhs_beverages = fit_lh_s10 + res_lh_s10*v_lh

  smpl {%samp_low}
  Sys_LH_S.sur(noprint)
  Sys_LH_S.fiml(noprint)
  scalar logL_lh_s_low_b = Sys_LH_S.@logl

  smpl {%samp_high}
  Sys_LH_S.sur(noprint)
  Sys_LH_S.fiml(noprint)
  scalar logL_lh_s_high_b = Sys_LH_S.@logl

  smpl {%samp_all}
  Sys_LH_S.sur(noprint)
  Sys_LH_S.fiml(noprint)
  scalar logL_lh_s_all_b = Sys_LH_S.@logl

  LR_boot_lh_s(!b) = 2 * ((logL_lh_s_low_b + logL_lh_s_high_b) - logL_lh_s_all_b)
next

' Compute p-value and critical values
scalar count_lh_s = 0
for !b = 1 to !nboot_lh
  if LR_boot_lh_s(!b) >= LR_obs_lh_s then
    count_lh_s = count_lh_s + 1
  endif
next
scalar pval_lh_s = count_lh_s / !nboot_lh

vector(!nboot_lh) LR_sort_lh_s = @sort(LR_boot_lh_s)
scalar cv90_lh_s = LR_sort_lh_s(@round(0.90*!nboot_lh))
scalar cv95_lh_s = LR_sort_lh_s(@round(0.95*!nboot_lh))
scalar cv99_lh_s = LR_sort_lh_s(@round(0.99*!nboot_lh))

' Restore data
series lhs_staples = lhs_staples_lh_orig
series lhs_meat = lhs_meat_lh_orig
series lhs_fish = lhs_fish_lh_orig
series lhs_milk = lhs_milk_lh_orig
series lhs_oils = lhs_oils_lh_orig
series lhs_fruits = lhs_fruits_lh_orig
series lhs_vegetables = lhs_vegetables_lh_orig
series lhs_other = lhs_other_lh_orig
series lhs_sweets = lhs_sweets_lh_orig
series lhs_beverages = lhs_beverages_lh_orig


'===========================================================
' TEST 3: PREFERENCE INDEPENDENCE (LOW vs HIGH POOLING)
'===========================================================

' 12.3.1: Create and estimate PI system
system Sys_LH_P

Sys_LH_P.append lhs_staples    = c(1)  + c(11)*logQ + c(21)*c(11)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
Sys_LH_P.append lhs_meat       = c(2)  + c(12)*logQ + c(21)*c(12)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
Sys_LH_P.append lhs_fish       = c(3)  + c(13)*logQ + c(21)*c(13)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
Sys_LH_P.append lhs_milk       = c(4)  + c(14)*logQ + c(21)*c(14)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
Sys_LH_P.append lhs_oils       = c(5)  + c(15)*logQ + c(21)*c(15)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
Sys_LH_P.append lhs_fruits     = c(6)  + c(16)*logQ + c(21)*c(16)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
Sys_LH_P.append lhs_vegetables = c(7)  + c(17)*logQ + c(21)*c(17)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
Sys_LH_P.append lhs_other      = c(8)  + c(18)*logQ + c(21)*c(18)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
Sys_LH_P.append lhs_sweets     = c(9)  + c(19)*logQ + c(21)*c(19)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)
Sys_LH_P.append lhs_beverages  = c(10) + c(20)*logQ + c(21)*c(20)*(c(11)*ln_staples_p + c(12)*ln_meat_p + c(13)*ln_fish_p + c(14)*ln_milk_p + c(15)*ln_oils_p + c(16)*ln_fruits_p + c(17)*ln_vegetables_p + c(18)*ln_other_p + c(19)*ln_sweets_p + c(20)*ln_beverages_p + (1-c(11)-c(12)-c(13)-c(14)-c(15)-c(16)-c(17)-c(18)-c(19)-c(20))*ln_alcohol_p)

' Estimate on all sample and extract residuals
smpl {%samp_all}
Sys_LH_P.fiml
Sys_LH_P.makeresids res_lh_p1 res_lh_p2 res_lh_p3 res_lh_p4 res_lh_p5 res_lh_p6 res_lh_p7 res_lh_p8 res_lh_p9 res_lh_p10

series fit_lh_p1 = lhs_staples - res_lh_p1
series fit_lh_p2 = lhs_meat - res_lh_p2
series fit_lh_p3 = lhs_fish - res_lh_p3
series fit_lh_p4 = lhs_milk - res_lh_p4
series fit_lh_p5 = lhs_oils - res_lh_p5
series fit_lh_p6 = lhs_fruits - res_lh_p6
series fit_lh_p7 = lhs_vegetables - res_lh_p7
series fit_lh_p8 = lhs_other - res_lh_p8
series fit_lh_p9 = lhs_sweets - res_lh_p9
series fit_lh_p10 = lhs_beverages - res_lh_p10

' Get observed LR statistic
smpl {%samp_low}
Sys_LH_P.fiml(noprint)
scalar logL_lh_p_low_obs = Sys_LH_P.@logl

smpl {%samp_high}
Sys_LH_P.fiml(noprint)
scalar logL_lh_p_high_obs = Sys_LH_P.@logl

smpl {%samp_all}
Sys_LH_P.fiml(noprint)
scalar logL_lh_p_all_obs = Sys_LH_P.@logl

scalar LR_obs_lh_p = 2 * ((logL_lh_p_low_obs + logL_lh_p_high_obs) - logL_lh_p_all_obs)

' Bootstrap loop
vector(!nboot_lh) LR_boot_lh_p
rndseed !seed_lh

for !b = 1 to !nboot_lh
  series v_lh = 2*(rnd>0.5) - 1

  series lhs_staples = fit_lh_p1 + res_lh_p1*v_lh
  series lhs_meat = fit_lh_p2 + res_lh_p2*v_lh
  series lhs_fish = fit_lh_p3 + res_lh_p3*v_lh
  series lhs_milk = fit_lh_p4 + res_lh_p4*v_lh
  series lhs_oils = fit_lh_p5 + res_lh_p5*v_lh
  series lhs_fruits = fit_lh_p6 + res_lh_p6*v_lh
  series lhs_vegetables = fit_lh_p7 + res_lh_p7*v_lh
  series lhs_other = fit_lh_p8 + res_lh_p8*v_lh
  series lhs_sweets = fit_lh_p9 + res_lh_p9*v_lh
  series lhs_beverages = fit_lh_p10 + res_lh_p10*v_lh

  smpl {%samp_low}
  Sys_LH_P.fiml(noprint)
  scalar logL_lh_p_low_b = Sys_LH_P.@logl

  smpl {%samp_high}
  Sys_LH_P.fiml(noprint)
  scalar logL_lh_p_high_b = Sys_LH_P.@logl

  smpl {%samp_all}
  Sys_LH_P.fiml(noprint)
  scalar logL_lh_p_all_b = Sys_LH_P.@logl

  LR_boot_lh_p(!b) = 2 * ((logL_lh_p_low_b + logL_lh_p_high_b) - logL_lh_p_all_b)
next

' Compute p-value and critical values
scalar count_lh_p = 0
for !b = 1 to !nboot_lh
  if LR_boot_lh_p(!b) >= LR_obs_lh_p then
    count_lh_p = count_lh_p + 1
  endif
next
scalar pval_lh_p = count_lh_p / !nboot_lh

vector(!nboot_lh) LR_sort_lh_p = @sort(LR_boot_lh_p)
scalar cv90_lh_p = LR_sort_lh_p(@round(0.90*!nboot_lh))
scalar cv95_lh_p = LR_sort_lh_p(@round(0.95*!nboot_lh))
scalar cv99_lh_p = LR_sort_lh_p(@round(0.99*!nboot_lh))

' Restore data
series lhs_staples = lhs_staples_lh_orig
series lhs_meat = lhs_meat_lh_orig
series lhs_fish = lhs_fish_lh_orig
series lhs_milk = lhs_milk_lh_orig
series lhs_oils = lhs_oils_lh_orig
series lhs_fruits = lhs_fruits_lh_orig
series lhs_vegetables = lhs_vegetables_lh_orig
series lhs_other = lhs_other_lh_orig
series lhs_sweets = lhs_sweets_lh_orig
series lhs_beverages = lhs_beverages_lh_orig


'===========================================================
' TEST 4: NO-PRICE EFFECT (LOW vs HIGH POOLING)
'===========================================================

' 12.4.1: Create and estimate no-price system
system Sys_LH_N

Sys_LH_N.append lhs_staples = c(1) + c(11)*logQ
Sys_LH_N.append lhs_meat = c(2) + c(12)*logQ
Sys_LH_N.append lhs_fish = c(3) + c(13)*logQ
Sys_LH_N.append lhs_milk = c(4) + c(14)*logQ
Sys_LH_N.append lhs_oils = c(5) + c(15)*logQ
Sys_LH_N.append lhs_fruits = c(6) + c(16)*logQ
Sys_LH_N.append lhs_vegetables = c(7) + c(17)*logQ
Sys_LH_N.append lhs_other = c(8) + c(18)*logQ
Sys_LH_N.append lhs_sweets = c(9) + c(19)*logQ
Sys_LH_N.append lhs_beverages = c(10) + c(20)*logQ

' Estimate on all sample and extract residuals
smpl {%samp_all}
Sys_LH_N.sur
Sys_LH_N.fiml
Sys_LH_N.makeresids res_lh_n1 res_lh_n2 res_lh_n3 res_lh_n4 res_lh_n5 res_lh_n6 res_lh_n7 res_lh_n8 res_lh_n9 res_lh_n10

series fit_lh_n1 = lhs_staples - res_lh_n1
series fit_lh_n2 = lhs_meat - res_lh_n2
series fit_lh_n3 = lhs_fish - res_lh_n3
series fit_lh_n4 = lhs_milk - res_lh_n4
series fit_lh_n5 = lhs_oils - res_lh_n5
series fit_lh_n6 = lhs_fruits - res_lh_n6
series fit_lh_n7 = lhs_vegetables - res_lh_n7
series fit_lh_n8 = lhs_other - res_lh_n8
series fit_lh_n9 = lhs_sweets - res_lh_n9
series fit_lh_n10 = lhs_beverages - res_lh_n10

' Get observed LR statistic
smpl {%samp_low}
Sys_LH_N.sur(noprint)
Sys_LH_N.fiml(noprint)
scalar logL_lh_n_low_obs = Sys_LH_N.@logl

smpl {%samp_high}
Sys_LH_N.sur(noprint)
Sys_LH_N.fiml(noprint)
scalar logL_lh_n_high_obs = Sys_LH_N.@logl

smpl {%samp_all}
Sys_LH_N.sur(noprint)
Sys_LH_N.fiml(noprint)
scalar logL_lh_n_all_obs = Sys_LH_N.@logl

scalar LR_obs_lh_n = 2 * ((logL_lh_n_low_obs + logL_lh_n_high_obs) - logL_lh_n_all_obs)

' Bootstrap loop
vector(!nboot_lh) LR_boot_lh_n
rndseed !seed_lh

for !b = 1 to !nboot_lh
  series v_lh = 2*(rnd>0.5) - 1

  series lhs_staples = fit_lh_n1 + res_lh_n1*v_lh
  series lhs_meat = fit_lh_n2 + res_lh_n2*v_lh
  series lhs_fish = fit_lh_n3 + res_lh_n3*v_lh
  series lhs_milk = fit_lh_n4 + res_lh_n4*v_lh
  series lhs_oils = fit_lh_n5 + res_lh_n5*v_lh
  series lhs_fruits = fit_lh_n6 + res_lh_n6*v_lh
  series lhs_vegetables = fit_lh_n7 + res_lh_n7*v_lh
  series lhs_other = fit_lh_n8 + res_lh_n8*v_lh
  series lhs_sweets = fit_lh_n9 + res_lh_n9*v_lh
  series lhs_beverages = fit_lh_n10 + res_lh_n10*v_lh

  smpl {%samp_low}
  Sys_LH_N.sur(noprint)
  Sys_LH_N.fiml(noprint)
  scalar logL_lh_n_low_b = Sys_LH_N.@logl

  smpl {%samp_high}
  Sys_LH_N.sur(noprint)
  Sys_LH_N.fiml(noprint)
  scalar logL_lh_n_high_b = Sys_LH_N.@logl

  smpl {%samp_all}
  Sys_LH_N.sur(noprint)
  Sys_LH_N.fiml(noprint)
  scalar logL_lh_n_all_b = Sys_LH_N.@logl

  LR_boot_lh_n(!b) = 2 * ((logL_lh_n_low_b + logL_lh_n_high_b) - logL_lh_n_all_b)
next

' Compute p-value and critical values
scalar count_lh_n = 0
for !b = 1 to !nboot_lh
  if LR_boot_lh_n(!b) >= LR_obs_lh_n then
    count_lh_n = count_lh_n + 1
  endif
next
scalar pval_lh_n = count_lh_n / !nboot_lh

vector(!nboot_lh) LR_sort_lh_n = @sort(LR_boot_lh_n)
scalar cv90_lh_n = LR_sort_lh_n(@round(0.90*!nboot_lh))
scalar cv95_lh_n = LR_sort_lh_n(@round(0.95*!nboot_lh))
scalar cv99_lh_n = LR_sort_lh_n(@round(0.99*!nboot_lh))

' Restore data
series lhs_staples = lhs_staples_lh_orig
series lhs_meat = lhs_meat_lh_orig
series lhs_fish = lhs_fish_lh_orig
series lhs_milk = lhs_milk_lh_orig
series lhs_oils = lhs_oils_lh_orig
series lhs_fruits = lhs_fruits_lh_orig
series lhs_vegetables = lhs_vegetables_lh_orig
series lhs_other = lhs_other_lh_orig
series lhs_sweets = lhs_sweets_lh_orig
series lhs_beverages = lhs_beverages_lh_orig


'-----------------------------------------------------------
' CREATE LOW vs HIGH POOLING TEST RESULTS TABLE
'-----------------------------------------------------------

table table_boot_pooltest_low_vs_high

table_boot_pooltest_low_vs_high(1,1) = "Bootstrap Pooling Test: Can Low and High Expenditure Data Be Combined?"
table_boot_pooltest_low_vs_high(1,2) = "Sample: 2017-2021 Pooled"
table_boot_pooltest_low_vs_high(2,1) = "Null Hypothesis: Structural parameters are the same for Low (Q1&Q2) and High (Q3&Q4) expenditure countries"
table_boot_pooltest_low_vs_high(3,1) = " "

table_boot_pooltest_low_vs_high(4,1) = "Model"
table_boot_pooltest_low_vs_high(4,2) = "LR Statistic"
table_boot_pooltest_low_vs_high(4,3) = "p-value"
table_boot_pooltest_low_vs_high(4,4) = "90% CV"
table_boot_pooltest_low_vs_high(4,5) = "95% CV"
table_boot_pooltest_low_vs_high(4,6) = "99% CV"
table_boot_pooltest_low_vs_high(4,7) = "Decision"

!row_lh = 5

' Row 1: Homogeneity
table_boot_pooltest_low_vs_high(!row_lh, 1) = "Homogeneity"
table_boot_pooltest_low_vs_high(!row_lh, 2) = @str(LR_obs_lh_h, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 3) = @str(pval_lh_h, "f.3")
table_boot_pooltest_low_vs_high(!row_lh, 4) = @str(cv90_lh_h, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 5) = @str(cv95_lh_h, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 6) = @str(cv99_lh_h, "f.2")
if pval_lh_h < 0.05 then
  table_boot_pooltest_low_vs_high(!row_lh, 7) = "Reject Pooling"
else
  table_boot_pooltest_low_vs_high(!row_lh, 7) = "Accept Pooling"
endif
!row_lh = !row_lh + 1

' Row 2: Symmetry + Homogeneity
table_boot_pooltest_low_vs_high(!row_lh, 1) = "Symmetry + Homogeneity"
table_boot_pooltest_low_vs_high(!row_lh, 2) = @str(LR_obs_lh_s, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 3) = @str(pval_lh_s, "f.3")
table_boot_pooltest_low_vs_high(!row_lh, 4) = @str(cv90_lh_s, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 5) = @str(cv95_lh_s, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 6) = @str(cv99_lh_s, "f.2")
if pval_lh_s < 0.05 then
  table_boot_pooltest_low_vs_high(!row_lh, 7) = "Reject Pooling"
else
  table_boot_pooltest_low_vs_high(!row_lh, 7) = "Accept Pooling"
endif
!row_lh = !row_lh + 1

' Row 3: Preference Independence
table_boot_pooltest_low_vs_high(!row_lh, 1) = "Preference Independence"
table_boot_pooltest_low_vs_high(!row_lh, 2) = @str(LR_obs_lh_p, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 3) = @str(pval_lh_p, "f.3")
table_boot_pooltest_low_vs_high(!row_lh, 4) = @str(cv90_lh_p, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 5) = @str(cv95_lh_p, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 6) = @str(cv99_lh_p, "f.2")
if pval_lh_p < 0.05 then
  table_boot_pooltest_low_vs_high(!row_lh, 7) = "Reject Pooling"
else
  table_boot_pooltest_low_vs_high(!row_lh, 7) = "Accept Pooling"
endif
!row_lh = !row_lh + 1

' Row 4: No-Price Effect
table_boot_pooltest_low_vs_high(!row_lh, 1) = "No-Price Effect"
table_boot_pooltest_low_vs_high(!row_lh, 2) = @str(LR_obs_lh_n, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 3) = @str(pval_lh_n, "f.3")
table_boot_pooltest_low_vs_high(!row_lh, 4) = @str(cv90_lh_n, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 5) = @str(cv95_lh_n, "f.2")
table_boot_pooltest_low_vs_high(!row_lh, 6) = @str(cv99_lh_n, "f.2")
if pval_lh_n < 0.05 then
  table_boot_pooltest_low_vs_high(!row_lh, 7) = "Reject Pooling"
else
  table_boot_pooltest_low_vs_high(!row_lh, 7) = "Accept Pooling"
endif
!row_lh = !row_lh + 1

' Blank row
!row_lh = !row_lh + 1

' Footnotes
table_boot_pooltest_low_vs_high(!row_lh, 1) = "Note: Wild residual bootstrap with " + @str(!nboot_lh) + " replications"
!row_lh = !row_lh + 1
table_boot_pooltest_low_vs_high(!row_lh, 1) = "LR statistic = 2 × [(logL_low + logL_high) - logL_all]"
!row_lh = !row_lh + 1
table_boot_pooltest_low_vs_high(!row_lh, 1) = "Low = Q1 & Q2 (lower expenditure per capita PPP countries)"
!row_lh = !row_lh + 1
table_boot_pooltest_low_vs_high(!row_lh, 1) = "High = Q3 & Q4 (higher expenditure per capita PPP countries)"
!row_lh = !row_lh + 1
table_boot_pooltest_low_vs_high(!row_lh, 1) = "p-value = proportion of bootstrap LR statistics >= observed LR"
!row_lh = !row_lh + 1
table_boot_pooltest_low_vs_high(!row_lh, 1) = "If p-value < 0.05: Reject pooling (different structural parameters for low vs high)"
!row_lh = !row_lh + 1
table_boot_pooltest_low_vs_high(!row_lh, 1) = "If p-value >= 0.05: Accept pooling (same structural parameters across income levels)"

show table_boot_pooltest_low_vs_high

' Restore pooled sample for subsequent analysis
smpl @all if year=2017 or year=2021

' Restore pooled sample for subsequent analysis
smpl @all if year=2017 or year=2021


'important: don't delete the following lines, restoring original SUR estimation
smpl @all if year=2017 or year=2021
Rot_GLS_homog_pooled.sur
rot_gls_symmetry_homog_pooled.sur

rot_pi_beta_endog_pooled.sur
rot_pi_beta_endog_pooled.fiml

rot_no_price_pooled.sur
rot_no_price_pooled.fiml

smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
Rot_GLS_homog_low_exp.sur
Rot_GLS_symmetry_homog_high_exp.sur

Rot_PI_beta_endog_low_exp.sur
Rot_PI_beta_endog_low_exp.fiml

Rot_No_price_low_exp.sur
Rot_No_price_low_exp.fiml

smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
Rot_GLS_homog_high_exp.sur
Rot_GLS_symmetry_homog_high_exp.sur

Rot_PI_beta_endog_high_exp.sur
Rot_PI_beta_endog_high_exp.fiml

Rot_No_price_high_exp.sur
Rot_No_price_high_exp.fiml


smpl @all if year=2017 or year=2021


'===========================================================
'===========================================================
' SECTION 12: INFORMATION INACCURACIES TABLE
'===========================================================
'===========================================================
' This section computes information inaccuracies to evaluate prediction quality
' following the methodology from Table 7 (Predictions of Consumption Patterns)
'
' Three prediction schemes:
'   1. Unconditional: w_hat = w_bar (cross-country mean)
'   2. Conditional on income: w_hat = w - residual from No-Price Effects model
'   3. Conditional on income and prices: w_hat = w - residual from Symmetry model
'
' Information Inaccuracy formula:
'   I_i = 100 * mean[ w_ic * log(w_ic / w_hat_ic) ]
'
' Output: Table with columns Low Income, High Income, Pooled
'         Rows: 11 commodities + All Food aggregate
'         Values show inaccuracy with % reduction from unconditional in parentheses

'----------------------------
' 12.1 Initialize Storage
'----------------------------

' Commodity names vector
svector(11) info_food_names
info_food_names(1) = "Staples"
info_food_names(2) = "Meat"
info_food_names(3) = "Fish"
info_food_names(4) = "Milk"
info_food_names(5) = "Oils & Fats"
info_food_names(6) = "Fruits"
info_food_names(7) = "Vegetables"
info_food_names(8) = "Other Foods"
info_food_names(9) = "Sweets"
info_food_names(10) = "Beverages"
info_food_names(11) = "Alcohol"

' Commodity suffixes for variable access
svector(11) info_comm_suffix
info_comm_suffix(1)  = "staples"
info_comm_suffix(2)  = "meat"
info_comm_suffix(3)  = "fish"
info_comm_suffix(4)  = "milk"
info_comm_suffix(5)  = "oils"
info_comm_suffix(6)  = "fruits"
info_comm_suffix(7)  = "vegetables"
info_comm_suffix(8)  = "other"
info_comm_suffix(9)  = "sweets"
info_comm_suffix(10) = "beverages"
info_comm_suffix(11) = "alcohol"

' Sample names
svector(3) info_sample_names
info_sample_names(1) = "low_exp"
info_sample_names(2) = "high_exp"
info_sample_names(3) = "pooled"

svector(3) info_sample_labels
info_sample_labels(1) = "Low Income"
info_sample_labels(2) = "High Income"
info_sample_labels(3) = "Pooled"

' Storage matrices: rows = 12 (11 commodities + All Food), cols = 3 samples
' One matrix per prediction scheme
matrix(12, 3) info_uncond      ' Unconditional
matrix(12, 3) info_income      ' Conditional on income (No-Price)
matrix(12, 3) info_price       ' Conditional on income + prices (Symmetry)
matrix(12, 3) info_pct_income  ' % reduction from unconditional (income)
matrix(12, 3) info_pct_price   ' % reduction from unconditional (price)

' Small epsilon to avoid log(0)
scalar info_epsilon = 0.0001


'----------------------------
' 12.2 Loop Over Samples
'----------------------------

for !samp = 1 to 3

  %info_sample = info_sample_names(!samp)
  
  '-----------------------------------------------------------
  ' 12.2.1 Set sample selection
  '-----------------------------------------------------------
  if !samp = 1 then
    ' Low expenditure: Q1 & Q2
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !samp = 2 then
      ' High expenditure: Q3 & Q4
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      ' Pooled: all data
      smpl @all if year=2017 or year=2021
    endif
  endif

  '-----------------------------------------------------------
  ' 12.2.2 Re-estimate No-Price Effects Model (for income-conditional)
  '-----------------------------------------------------------
  ' System name: Rot_noprice_info_{sample}
  
  %sys_noprice = "Rot_noprice_info_" + %info_sample
  
  system {%sys_noprice}
  
  {%sys_noprice}.append lhs_staples    = c(1)  + c(11)*logQ
  {%sys_noprice}.append lhs_meat       = c(2)  + c(12)*logQ
  {%sys_noprice}.append lhs_fish       = c(3)  + c(13)*logQ
  {%sys_noprice}.append lhs_milk       = c(4)  + c(14)*logQ
  {%sys_noprice}.append lhs_oils       = c(5)  + c(15)*logQ
  {%sys_noprice}.append lhs_fruits     = c(6)  + c(16)*logQ
  {%sys_noprice}.append lhs_vegetables = c(7)  + c(17)*logQ
  {%sys_noprice}.append lhs_other      = c(8)  + c(18)*logQ
  {%sys_noprice}.append lhs_sweets     = c(9)  + c(19)*logQ
  {%sys_noprice}.append lhs_beverages  = c(10) + c(20)*logQ
  
  ' Initialize coefficients
  c(1)  = 0
  c(2)  = 0
  c(3)  = 0
  c(4)  = 0
  c(5)  = 0
  c(6)  = 0
  c(7)  = 0
  c(8)  = 0
  c(9)  = 0
  c(10) = 0
  c(11) = beta_staples
  c(12) = beta_meat
  c(13) = beta_fish
  c(14) = beta_milk
  c(15) = beta_oils
  c(16) = beta_fruits
  c(17) = beta_vegetables
  c(18) = beta_other
  c(19) = beta_sweets
  c(20) = beta_beverages
  
  {%sys_noprice}.sur
  
  ' Extract residuals for 10 estimated commodities
  {%sys_noprice}.makeresids res_info_np_staples res_info_np_meat res_info_np_fish res_info_np_milk res_info_np_oils res_info_np_fruits res_info_np_vegetables res_info_np_other res_info_np_sweets res_info_np_beverages
  
  ' Recover Alcohol residual via adding-up: sum of residuals = 0
  series res_info_np_alcohol = -(res_info_np_staples + res_info_np_meat + res_info_np_fish + res_info_np_milk + res_info_np_oils + res_info_np_fruits + res_info_np_vegetables + res_info_np_other + res_info_np_sweets + res_info_np_beverages)

  '-----------------------------------------------------------
  ' 12.2.3 Re-estimate Symmetry+Homogeneity Model (for income+price-conditional)
  '-----------------------------------------------------------
  ' System name: Rot_symhom_info_{sample}
  
  %sys_symhom = "Rot_symhom_info_" + %info_sample
  
  system {%sys_symhom}
  
  {%sys_symhom}.append lhs_staples    = c(1)  + c(11)*logQ + c(101)*ln_staples_p    + c(102)*ln_meat_p       + c(103)*ln_fish_p       + c(104)*ln_milk_p       + c(105)*ln_oils_p       + c(106)*ln_fruits_p     + c(107)*ln_vegetables_p + c(108)*ln_other_p      + c(109)*ln_sweets_p     + c(110)*ln_beverages_p  - (c(101)+c(102)+c(103)+c(104)+c(105)+c(106)+c(107)+c(108)+c(109)+c(110))*ln_alcohol_p

  {%sys_symhom}.append lhs_meat       = c(2)  + c(12)*logQ + c(102)*ln_staples_p    + c(111)*ln_meat_p       + c(112)*ln_fish_p       + c(113)*ln_milk_p       + c(114)*ln_oils_p       + c(115)*ln_fruits_p     + c(116)*ln_vegetables_p + c(117)*ln_other_p      + c(118)*ln_sweets_p     + c(119)*ln_beverages_p  - (c(102)+c(111)+c(112)+c(113)+c(114)+c(115)+c(116)+c(117)+c(118)+c(119))*ln_alcohol_p

  {%sys_symhom}.append lhs_fish       = c(3)  + c(13)*logQ + c(103)*ln_staples_p    + c(112)*ln_meat_p       + c(120)*ln_fish_p       + c(121)*ln_milk_p       + c(122)*ln_oils_p       + c(123)*ln_fruits_p     + c(124)*ln_vegetables_p + c(125)*ln_other_p      + c(126)*ln_sweets_p     + c(127)*ln_beverages_p  - (c(103)+c(112)+c(120)+c(121)+c(122)+c(123)+c(124)+c(125)+c(126)+c(127))*ln_alcohol_p

  {%sys_symhom}.append lhs_milk       = c(4)  + c(14)*logQ + c(104)*ln_staples_p    + c(113)*ln_meat_p       + c(121)*ln_fish_p       + c(128)*ln_milk_p       + c(129)*ln_oils_p       + c(130)*ln_fruits_p     + c(131)*ln_vegetables_p + c(132)*ln_other_p      + c(133)*ln_sweets_p     + c(134)*ln_beverages_p  - (c(104)+c(113)+c(121)+c(128)+c(129)+c(130)+c(131)+c(132)+c(133)+c(134))*ln_alcohol_p

  {%sys_symhom}.append lhs_oils       = c(5)  + c(15)*logQ + c(105)*ln_staples_p    + c(114)*ln_meat_p       + c(122)*ln_fish_p       + c(129)*ln_milk_p       + c(135)*ln_oils_p       + c(136)*ln_fruits_p     + c(137)*ln_vegetables_p + c(138)*ln_other_p      + c(139)*ln_sweets_p     + c(140)*ln_beverages_p  - (c(105)+c(114)+c(122)+c(129)+c(135)+c(136)+c(137)+c(138)+c(139)+c(140))*ln_alcohol_p

  {%sys_symhom}.append lhs_fruits     = c(6)  + c(16)*logQ + c(106)*ln_staples_p    + c(115)*ln_meat_p       + c(123)*ln_fish_p       + c(130)*ln_milk_p       + c(136)*ln_oils_p       + c(141)*ln_fruits_p     + c(142)*ln_vegetables_p + c(143)*ln_other_p      + c(144)*ln_sweets_p     + c(145)*ln_beverages_p  - (c(106)+c(115)+c(123)+c(130)+c(136)+c(141)+c(142)+c(143)+c(144)+c(145))*ln_alcohol_p

  {%sys_symhom}.append lhs_vegetables = c(7)  + c(17)*logQ + c(107)*ln_staples_p    + c(116)*ln_meat_p       + c(124)*ln_fish_p       + c(131)*ln_milk_p       + c(137)*ln_oils_p       + c(142)*ln_fruits_p     + c(146)*ln_vegetables_p + c(147)*ln_other_p      + c(148)*ln_sweets_p     + c(149)*ln_beverages_p  - (c(107)+c(116)+c(124)+c(131)+c(137)+c(142)+c(146)+c(147)+c(148)+c(149))*ln_alcohol_p

  {%sys_symhom}.append lhs_other      = c(8)  + c(18)*logQ + c(108)*ln_staples_p    + c(117)*ln_meat_p       + c(125)*ln_fish_p       + c(132)*ln_milk_p       + c(138)*ln_oils_p       + c(143)*ln_fruits_p     + c(147)*ln_vegetables_p + c(150)*ln_other_p      + c(151)*ln_sweets_p     + c(152)*ln_beverages_p  - (c(108)+c(117)+c(125)+c(132)+c(138)+c(143)+c(147)+c(150)+c(151)+c(152))*ln_alcohol_p

  {%sys_symhom}.append lhs_sweets     = c(9)  + c(19)*logQ + c(109)*ln_staples_p    + c(118)*ln_meat_p       + c(126)*ln_fish_p       + c(133)*ln_milk_p       + c(139)*ln_oils_p       + c(144)*ln_fruits_p     + c(148)*ln_vegetables_p + c(151)*ln_other_p      + c(153)*ln_sweets_p     + c(154)*ln_beverages_p  - (c(109)+c(118)+c(126)+c(133)+c(139)+c(144)+c(148)+c(151)+c(153)+c(154))*ln_alcohol_p

  {%sys_symhom}.append lhs_beverages  = c(10) + c(20)*logQ + c(110)*ln_staples_p    + c(119)*ln_meat_p       + c(127)*ln_fish_p       + c(134)*ln_milk_p       + c(140)*ln_oils_p       + c(145)*ln_fruits_p     + c(149)*ln_vegetables_p + c(152)*ln_other_p      + c(154)*ln_sweets_p     + c(155)*ln_beverages_p  - (c(110)+c(119)+c(127)+c(134)+c(140)+c(145)+c(149)+c(152)+c(154)+c(155))*ln_alcohol_p

  {%sys_symhom}.sur
  
  ' Extract residuals for 10 estimated commodities
  {%sys_symhom}.makeresids res_info_sh_staples res_info_sh_meat res_info_sh_fish res_info_sh_milk res_info_sh_oils res_info_sh_fruits res_info_sh_vegetables res_info_sh_other res_info_sh_sweets res_info_sh_beverages
  
  ' Recover Alcohol residual via adding-up: sum of residuals = 0
  series res_info_sh_alcohol = -(res_info_sh_staples + res_info_sh_meat + res_info_sh_fish + res_info_sh_milk + res_info_sh_oils + res_info_sh_fruits + res_info_sh_vegetables + res_info_sh_other + res_info_sh_sweets + res_info_sh_beverages)

  '-----------------------------------------------------------
  ' 12.2.4 Compute Mean Budget Shares (Unconditional Prediction)
  '-----------------------------------------------------------
  scalar wbar_staples    = @mean(staples_w)
  scalar wbar_meat       = @mean(meat_w)
  scalar wbar_fish       = @mean(fish_w)
  scalar wbar_milk       = @mean(milk_w)
  scalar wbar_oils       = @mean(oils_w)
  scalar wbar_fruits     = @mean(fruits_w)
  scalar wbar_vegetables = @mean(vegetables_w)
  scalar wbar_other      = @mean(other_w)
  scalar wbar_sweets     = @mean(sweets_w)
  scalar wbar_beverages  = @mean(beverages_w)
  scalar wbar_alcohol    = @mean(alcohol_w)

  '-----------------------------------------------------------
  ' 12.2.5 Compute Predicted Budget Shares
  '-----------------------------------------------------------
  ' CORRECTED PER EQUATION A4.4: ŵ_ic = w_ic - ε̂_ic
  ' The predicted budget share is simply the actual share minus the residual
  ' This follows from the Rotterdam specification where LHS = w̄ × (ln q - ln Q)
  ' and the residual ε̂ represents the deviation from predicted LHS
  
  ' Step 1: Compute quantity relatives (ln q_i - ln Q) for all commodities
  ' (Keep these for reference and potential alternative calculations)
  series dlnq_staples    = ln_staples_q - logQ
  series dlnq_meat       = ln_meat_q - logQ
  series dlnq_fish       = ln_fish_q - logQ
  series dlnq_milk       = ln_milk_q - logQ
  series dlnq_oils       = ln_oils_q - logQ
  series dlnq_fruits     = ln_fruits_q - logQ
  series dlnq_vegetables = ln_vegetables_q - logQ
  series dlnq_other      = ln_other_q - logQ
  series dlnq_sweets     = ln_sweets_q - logQ
  series dlnq_beverages  = ln_beverages_q - logQ
  series dlnq_alcohol    = ln_alcohol_q - logQ
  
  ' Step 2: Compute fitted LHS (predicted w × (ln q - ln Q))
  ' (Keep these for reference - they represent the fitted values of LHS)
  ' Income-conditional (No-Price model)
  series lhs_fitted_np_staples    = lhs_staples - res_info_np_staples
  series lhs_fitted_np_meat       = lhs_meat - res_info_np_meat
  series lhs_fitted_np_fish       = lhs_fish - res_info_np_fish
  series lhs_fitted_np_milk       = lhs_milk - res_info_np_milk
  series lhs_fitted_np_oils       = lhs_oils - res_info_np_oils
  series lhs_fitted_np_fruits     = lhs_fruits - res_info_np_fruits
  series lhs_fitted_np_vegetables = lhs_vegetables - res_info_np_vegetables
  series lhs_fitted_np_other      = lhs_other - res_info_np_other
  series lhs_fitted_np_sweets     = lhs_sweets - res_info_np_sweets
  series lhs_fitted_np_beverages  = lhs_beverages - res_info_np_beverages
  
  ' Recover Alcohol fitted LHS via adding-up: sum of fitted LHS = 0
  series lhs_fitted_np_alcohol = -(lhs_fitted_np_staples + lhs_fitted_np_meat + lhs_fitted_np_fish + lhs_fitted_np_milk + lhs_fitted_np_oils + lhs_fitted_np_fruits + lhs_fitted_np_vegetables + lhs_fitted_np_other + lhs_fitted_np_sweets + lhs_fitted_np_beverages)
  
  ' Income+Price-conditional (Symmetry+Homogeneity model)
  series lhs_fitted_sh_staples    = lhs_staples - res_info_sh_staples
  series lhs_fitted_sh_meat       = lhs_meat - res_info_sh_meat
  series lhs_fitted_sh_fish       = lhs_fish - res_info_sh_fish
  series lhs_fitted_sh_milk       = lhs_milk - res_info_sh_milk
  series lhs_fitted_sh_oils       = lhs_oils - res_info_sh_oils
  series lhs_fitted_sh_fruits     = lhs_fruits - res_info_sh_fruits
  series lhs_fitted_sh_vegetables = lhs_vegetables - res_info_sh_vegetables
  series lhs_fitted_sh_other      = lhs_other - res_info_sh_other
  series lhs_fitted_sh_sweets     = lhs_sweets - res_info_sh_sweets
  series lhs_fitted_sh_beverages  = lhs_beverages - res_info_sh_beverages
  
  ' Recover Alcohol fitted LHS via adding-up
  series lhs_fitted_sh_alcohol = -(lhs_fitted_sh_staples + lhs_fitted_sh_meat + lhs_fitted_sh_fish + lhs_fitted_sh_milk + lhs_fitted_sh_oils + lhs_fitted_sh_fruits + lhs_fitted_sh_vegetables + lhs_fitted_sh_other + lhs_fitted_sh_sweets + lhs_fitted_sh_beverages)
  
  ' Step 3: Compute predicted budget shares per equation A4.4: ŵ_ic = w_ic - ε̂_ic
  ' Income-conditional predictions (No-Price model)
  series what_np_staples    = staples_w - res_info_np_staples
  series what_np_meat       = meat_w - res_info_np_meat
  series what_np_fish       = fish_w - res_info_np_fish
  series what_np_milk       = milk_w - res_info_np_milk
  series what_np_oils       = oils_w - res_info_np_oils
  series what_np_fruits     = fruits_w - res_info_np_fruits
  series what_np_vegetables = vegetables_w - res_info_np_vegetables
  series what_np_other      = other_w - res_info_np_other
  series what_np_sweets     = sweets_w - res_info_np_sweets
  series what_np_beverages  = beverages_w - res_info_np_beverages
  series what_np_alcohol    = alcohol_w - res_info_np_alcohol
  
  ' Income+Price-conditional predictions (Symmetry+Homogeneity model)
  series what_sh_staples    = staples_w - res_info_sh_staples
  series what_sh_meat       = meat_w - res_info_sh_meat
  series what_sh_fish       = fish_w - res_info_sh_fish
  series what_sh_milk       = milk_w - res_info_sh_milk
  series what_sh_oils       = oils_w - res_info_sh_oils
  series what_sh_fruits     = fruits_w - res_info_sh_fruits
  series what_sh_vegetables = vegetables_w - res_info_sh_vegetables
  series what_sh_other      = other_w - res_info_sh_other
  series what_sh_sweets     = sweets_w - res_info_sh_sweets
  series what_sh_beverages  = beverages_w - res_info_sh_beverages
  series what_sh_alcohol    = alcohol_w - res_info_sh_alcohol

  '-----------------------------------------------------------
  ' 12.2.6 Calculate Information Inaccuracies
  '-----------------------------------------------------------
  ' CORRECTED Formula: I = 100 × mean[ Σ_i w_ic × log(w_ic / ŵ_ic) ]
  ' First sum contributions across commodities per observation, then average
  
  ' Step 1: Compute "All Food" aggregate (row 12) using correct formula
  ' Unconditional: sum contributions across commodities for each observation, then average
  series info_contrib_all_uncond = 0
  for !c = 1 to 11
    %comm = info_comm_suffix(!c)
    scalar wbar_temp = wbar_{%comm}
    if wbar_temp < info_epsilon then
      wbar_temp = info_epsilon
    endif
    ' Protect actual budget shares from log(0)
    series w_actual_safe = @recode({%comm}_w < info_epsilon, info_epsilon, {%comm}_w)
    series info_contrib_all_uncond = info_contrib_all_uncond + w_actual_safe * @log(w_actual_safe / wbar_temp)
  next
  scalar I_uncond_all = 100 * @mean(info_contrib_all_uncond)
  
  ' Income-conditional: use No-Price model predictions
  series info_contrib_all_income = 0
  for !c = 1 to 11
    %comm = info_comm_suffix(!c)
    series what_temp = what_np_{%comm}
    ' Replace NA or values below epsilon with epsilon
    series what_safe = @recode(@isna(what_temp) or what_temp < info_epsilon, info_epsilon, what_temp)
    ' Protect actual budget shares from log(0)
    series w_actual_safe = @recode({%comm}_w < info_epsilon, info_epsilon, {%comm}_w)
    series info_contrib_all_income = info_contrib_all_income + w_actual_safe * @log(w_actual_safe / what_safe)
  next
  scalar I_income_all = 100 * @mean(info_contrib_all_income)
  
  ' Income+Price-conditional: use Symmetry model predictions
  series info_contrib_all_price = 0
  for !c = 1 to 11
    %comm = info_comm_suffix(!c)
    series what_temp = what_sh_{%comm}
    ' Replace NA or values below epsilon with epsilon
    series what_safe = @recode(@isna(what_temp) or what_temp < info_epsilon, info_epsilon, what_temp)
    ' Protect actual budget shares from log(0)
    series w_actual_safe = @recode({%comm}_w < info_epsilon, info_epsilon, {%comm}_w)
    series info_contrib_all_price = info_contrib_all_price + w_actual_safe * @log(w_actual_safe / what_safe)
  next
  scalar I_price_all = 100 * @mean(info_contrib_all_price)
  
  ' Store "All Food" aggregate in row 12
  info_uncond(12, !samp) = I_uncond_all
  info_income(12, !samp) = I_income_all
  info_price(12, !samp) = I_price_all
  
  ' Compute percentage changes for "All Food" (negative = improvement/reduction)
  if @abs(I_uncond_all) > 0.0001 then
    info_pct_income(12, !samp) = (I_income_all - I_uncond_all) / I_uncond_all * 100
    info_pct_price(12, !samp) = (I_price_all - I_uncond_all) / I_uncond_all * 100
  else
    info_pct_income(12, !samp) = 0
    info_pct_price(12, !samp) = 0
  endif
  
  ' Step 2: Compute individual commodity inaccuracies (rows 1-11)
  for !c = 1 to 11
    %comm = info_comm_suffix(!c)
    
    ' Unconditional
    scalar wbar_temp = wbar_{%comm}
    if wbar_temp < info_epsilon then
      wbar_temp = info_epsilon
    endif
    ' Protect actual budget shares from log(0)
    series w_actual_safe = @recode({%comm}_w < info_epsilon, info_epsilon, {%comm}_w)
    series temp_contrib = w_actual_safe * @log(w_actual_safe / wbar_temp)
    scalar I_c_uncond = 100 * @mean(temp_contrib)
    info_uncond(!c, !samp) = I_c_uncond
    
    ' Income-conditional
    series what_temp = what_np_{%comm}
    series what_safe = @recode(@isna(what_temp) or what_temp < info_epsilon, info_epsilon, what_temp)
    series w_actual_safe = @recode({%comm}_w < info_epsilon, info_epsilon, {%comm}_w)
    series temp_contrib = w_actual_safe * @log(w_actual_safe / what_safe)
    scalar I_c_income = 100 * @mean(temp_contrib)
    info_income(!c, !samp) = I_c_income
    
    ' Income+Price-conditional
    series what_temp = what_sh_{%comm}
    series what_safe = @recode(@isna(what_temp) or what_temp < info_epsilon, info_epsilon, what_temp)
    series w_actual_safe = @recode({%comm}_w < info_epsilon, info_epsilon, {%comm}_w)
    series temp_contrib = w_actual_safe * @log(w_actual_safe / what_safe)
    scalar I_c_price = 100 * @mean(temp_contrib)
    info_price(!c, !samp) = I_c_price
    
    ' Percentage changes (negative = improvement/reduction)
    if @abs(I_c_uncond) > 0.0001 then
      info_pct_income(!c, !samp) = (I_c_income - I_c_uncond) / I_c_uncond * 100
      info_pct_price(!c, !samp) = (I_c_price - I_c_uncond) / I_c_uncond * 100
    else
      info_pct_income(!c, !samp) = 0
      info_pct_price(!c, !samp) = 0
    endif
  next  ' End commodity loop

next  ' End sample loop



'----------------------------
' 12.3 Create Results Table
'----------------------------
' Format: Commodity | Prediction | Low Income | High Income | Pooled

table(50, 12) table_info_inaccuracy

' Title and headers
table_info_inaccuracy(1, 1) = "Table: Predictions of Consumption Patterns (Information Inaccuracies)"
table_info_inaccuracy(2, 1) = "Method: Rotterdam Demand System with 11 Food Categories"
table_info_inaccuracy(3, 1) = ""

' Column headers
table_info_inaccuracy(4, 1) = "Commodity"
table_info_inaccuracy(4, 2) = "Prediction"
table_info_inaccuracy(4, 3) = "Low Income"
table_info_inaccuracy(4, 4) = "High Income"
table_info_inaccuracy(4, 5) = "Pooled"

table_info_inaccuracy(5, 1) = ""
table_info_inaccuracy(5, 2) = ""
table_info_inaccuracy(5, 3) = "(Q1 & Q2)"
table_info_inaccuracy(5, 4) = "(Q3 & Q4)"
table_info_inaccuracy(5, 5) = "(All)"

!row = 6

' Loop through commodities and prediction types
for !c = 1 to 12
  
  if !c <= 11 then
    %comm_name = info_food_names(!c)
  else
    %comm_name = "All Food Commodities"
  endif
  
  ' --- Unconditional row ---
  table_info_inaccuracy(!row, 1) = %comm_name
  table_info_inaccuracy(!row, 2) = "Unconditional (w_bar)"
  
  for !s = 1 to 3
    table_info_inaccuracy(!row, 2+!s) = @str(info_uncond(!c, !s), "f.2")
  next
  !row = !row + 1
  
  ' --- Conditional on income row ---
  table_info_inaccuracy(!row, 1) = ""
  table_info_inaccuracy(!row, 2) = "Conditional on income"
  
  for !s = 1 to 3
    %val = @str(info_income(!c, !s), "f.2")
    %pct = @str(info_pct_income(!c, !s), "f.0")
    table_info_inaccuracy(!row, 2+!s) = %val + " (" + %pct + "%)"
  next
  !row = !row + 1
  
  ' --- Conditional on income and prices row ---
  table_info_inaccuracy(!row, 1) = ""
  table_info_inaccuracy(!row, 2) = "Conditional on income & prices"
  
  for !s = 1 to 3
    %val = @str(info_price(!c, !s), "f.2")
    %pct = @str(info_pct_price(!c, !s), "f.0")
    table_info_inaccuracy(!row, 2+!s) = %val + " (" + %pct + "%)"
  next
  !row = !row + 1
  
  ' Add blank row between commodities
  !row = !row + 1
  
next  ' End commodity display loop


' Add notes at bottom
!row = !row + 1
table_info_inaccuracy(!row, 1) = "Notes:"
!row = !row + 1
table_info_inaccuracy(!row, 1) = "1. Information inaccuracy: I = 100 * mean[ w_ic * log(w_ic / w_hat_ic) ]"
!row = !row + 1
table_info_inaccuracy(!row, 1) = "2. Unconditional: w_hat = sample mean of budget shares"
!row = !row + 1
table_info_inaccuracy(!row, 1) = "3. Conditional on income: w_hat from No-Price Effects Rotterdam model"
!row = !row + 1
table_info_inaccuracy(!row, 1) = "4. Conditional on income & prices: w_hat from Symmetry+Homogeneity Rotterdam model"
!row = !row + 1
table_info_inaccuracy(!row, 1) = "5. Values in parentheses show % reduction from unconditional baseline"
!row = !row + 1
table_info_inaccuracy(!row, 1) = "6. Alcohol (11th commodity) recovered via adding-up constraints"

' Show the table
show table_info_inaccuracy


'----------------------------
' 12.4 Create Summary Table (Compact Format)
'----------------------------
' More compact table similar to Table 7 format

table(20, 8) table_info_summary

table_info_summary(1, 1) = "Table: Information Inaccuracies Summary"
table_info_summary(2, 1) = ""

' Headers
table_info_summary(3, 1) = "Prediction Scheme"
table_info_summary(3, 2) = "Low Income"
table_info_summary(3, 3) = ""
table_info_summary(3, 4) = "High Income"
table_info_summary(3, 5) = ""
table_info_summary(3, 6) = "Pooled"
table_info_summary(3, 7) = ""

table_info_summary(4, 1) = ""
table_info_summary(4, 2) = "Value"
table_info_summary(4, 3) = "(% chg)"
table_info_summary(4, 4) = "Value"
table_info_summary(4, 5) = "(% chg)"
table_info_summary(4, 6) = "Value"
table_info_summary(4, 7) = "(% chg)"

' Panel A: All Food Commodities
table_info_summary(5, 1) = "A. All Food Commodities"

' Unconditional
table_info_summary(6, 1) = "Unconditional"
table_info_summary(6, 2) = @str(info_uncond(12, 1), "f.2")
table_info_summary(6, 3) = "--"
table_info_summary(6, 4) = @str(info_uncond(12, 2), "f.2")
table_info_summary(6, 5) = "--"
table_info_summary(6, 6) = @str(info_uncond(12, 3), "f.2")
table_info_summary(6, 7) = "--"

' Conditional on income
table_info_summary(7, 1) = "Conditional on income"
table_info_summary(7, 2) = @str(info_income(12, 1), "f.2")
table_info_summary(7, 3) = "(" + @str(info_pct_income(12, 1), "f.0") + "%)"
table_info_summary(7, 4) = @str(info_income(12, 2), "f.2")
table_info_summary(7, 5) = "(" + @str(info_pct_income(12, 2), "f.0") + "%)"
table_info_summary(7, 6) = @str(info_income(12, 3), "f.2")
table_info_summary(7, 7) = "(" + @str(info_pct_income(12, 3), "f.0") + "%)"

' Conditional on income and prices
table_info_summary(8, 1) = "Conditional on income & prices"
table_info_summary(8, 2) = @str(info_price(12, 1), "f.2")
table_info_summary(8, 3) = "(" + @str(info_pct_price(12, 1), "f.0") + "%)"
table_info_summary(8, 4) = @str(info_price(12, 2), "f.2")
table_info_summary(8, 5) = "(" + @str(info_pct_price(12, 2), "f.0") + "%)"
table_info_summary(8, 6) = @str(info_price(12, 3), "f.2")
table_info_summary(8, 7) = "(" + @str(info_pct_price(12, 3), "f.0") + "%)"

' Show summary table
show table_info_summary

' Restore full sample
smpl @all if year=2017 or year=2021

' Display completion message
@uiprompt("Section 12 complete: Information Inaccuracies tables created. Check table_info_inaccuracy and table_info_summary.")



'===========================================================
' SECTION 13: HICKSIAN CROSS-PRICE ELASTICITY MATRIX EXPORT
'===========================================================
' Exports full 11x11 Hicksian CPE matrices and bootstrap SEs
' from symmetry-restricted SUR estimation to CSV files
'
' For three samples: Pooled, Low Expenditure, High Expenditure
'
' Hicksian CPE formula: eps^H_ij = pi_ij / w_i
' Bootstrap SE:         SE(eps^H_ij) = SE(pi_ij) / w_i
'
' Output files (6 total):
'   hicksian_cpe_{sample}.csv      - 11x11 elasticity matrix
'   hicksian_cpe_se_{sample}.csv   - 11x11 bootstrap SE matrix
' where {sample} = pooled, low_exp, high_exp


'-----------------------------------------------------------
' 13.0: Setup
'-----------------------------------------------------------

' Category labels (row/column headers for exported CSVs)
svector(11) cpe_cat_names
cpe_cat_names(1)  = "Staples"
cpe_cat_names(2)  = "Meat"
cpe_cat_names(3)  = "Fish"
cpe_cat_names(4)  = "Milk"
cpe_cat_names(5)  = "Oils"
cpe_cat_names(6)  = "Fruits"
cpe_cat_names(7)  = "Vegetables"
cpe_cat_names(8)  = "Other"
cpe_cat_names(9)  = "Sweets"
cpe_cat_names(10) = "Beverages"
cpe_cat_names(11) = "Alcohol"

' Build c() coefficient index mapping for symmetric 10x10 price matrix
' Under symmetry, pi_ij = pi_ji share the same c() coefficient
' c_idx_map(i,j) gives the c() number for pi_ij
'
' Layout of 55 unique symmetric coefficients c(101)..c(155):
'   Row i diagonal starts at: 101 + 10(i-1) - (i-2)(i-1)/2
'   For j >= i: c_index = diag_start + (j - i)

matrix(10,10) c_idx_map

for !i = 1 to 10
  !diag_c = 101 + 10*(!i-1) - (!i-2)*(!i-1)/2
  for !j = !i to 10
    c_idx_map(!i, !j) = !diag_c + (!j - !i)
    c_idx_map(!j, !i) = !diag_c + (!j - !i)
  next
next

' Sample configuration
!n_cpe_samples = 3

svector(!n_cpe_samples) cpe_suff
svector(!n_cpe_samples) cpe_sysname

cpe_suff(1) = "low_exp"
cpe_suff(2) = "high_exp"
cpe_suff(3) = "pooled"

cpe_sysname(1) = "Rot_GLS_symmetry_homog_low_exp"
cpe_sysname(2) = "Rot_GLS_symmetry_homog_high_exp"
cpe_sysname(3) = "Rot_GLS_symmetry_homog_pooled"


'-----------------------------------------------------------
' 13.1: Loop over samples - build and export CPE matrices
'-----------------------------------------------------------

for !s = 1 to !n_cpe_samples

  '-----------------------------------------------------------
  ' 13.1.1: Set sample
  '-----------------------------------------------------------
  if !s = 1 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  endif
  if !s = 2 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
  endif
  if !s = 3 then
    smpl @all if year=2017 or year=2021
  endif

  %suff = cpe_suff(!s)
  %sys  = cpe_sysname(!s)


  '-----------------------------------------------------------
  ' 13.1.2: Re-estimate SUR to set c() coefficients
  '-----------------------------------------------------------
  {%sys}.sur

  !ncoef_est = {%sys}.@ncoefs


  '-----------------------------------------------------------
  ' 13.1.3: Compute mean budget shares for current sample
  '-----------------------------------------------------------
  vector(11) w_cpe
  w_cpe(1)  = @mean(staples_w)
  w_cpe(2)  = @mean(meat_w)
  w_cpe(3)  = @mean(fish_w)
  w_cpe(4)  = @mean(milk_w)
  w_cpe(5)  = @mean(oils_w)
  w_cpe(6)  = @mean(fruits_w)
  w_cpe(7)  = @mean(vegetables_w)
  w_cpe(8)  = @mean(other_w)
  w_cpe(9)  = @mean(sweets_w)
  w_cpe(10) = @mean(beverages_w)
  w_cpe(11) = @mean(alcohol_w)


  '-----------------------------------------------------------
  ' 13.1.4: Build full 11x11 Slutsky (pi) coefficient matrix
  '-----------------------------------------------------------
  matrix(11,11) pi_full

  ' --- 10x10 estimated block from c() values ---
  for !i = 1 to 10
    for !j = 1 to 10
      !cidx = c_idx_map(!i, !j)
      pi_full(!i, !j) = c(!cidx)
    next
  next

  ' --- Row 11 (Alcohol): adding-up on columns ---
  ' pi_11,j = -SUM_{i=1}^{10} pi_ij  for each j
  for !j = 1 to 10
    !colsum = 0
    for !i = 1 to 10
      !colsum = !colsum + pi_full(!i, !j)
    next
    pi_full(11, !j) = -!colsum
  next

  ' --- Column 11: Slutsky symmetry pi_i,11 = pi_11,i ---
  for !i = 1 to 10
    pi_full(!i, 11) = pi_full(11, !i)
  next

  ' --- pi_11,11: homogeneity on row 11 ---
  ' pi_11,11 = -SUM_{j=1}^{10} pi_11,j
  !rowsum = 0
  for !j = 1 to 10
    !rowsum = !rowsum + pi_full(11, !j)
  next
  pi_full(11, 11) = -!rowsum


  '-----------------------------------------------------------
  ' 13.1.5: Build 11x11 Hicksian CPE matrix
  ' eps^H_ij = pi_ij / w_i
  '-----------------------------------------------------------
  matrix(11,11) eps_h_full

  for !i = 1 to 11
    for !j = 1 to 11
      eps_h_full(!i, !j) = pi_full(!i, !j) / w_cpe(!i)
    next
  next


  '-----------------------------------------------------------
  ' 13.1.6: Build 11x11 bootstrap SE matrix
  '-----------------------------------------------------------
  ' Uses stored coef objects: boot_se_coef_symmetry_{suffix}
  '
  ' Column mapping in boot_se vectors (same structure as boot_coefs):
  '   Cols 21-75:             c(101)-c(155), via col = c_index - 80
  '   Cols ncoef_est+3..+12: pi_11,1 .. pi_11,10  (recovered)
  '   Col  ncoef_est+13:     pi_11,11             (recovered)
  '   Cols ncoef_est+14..+23: pi_1,11 .. pi_10,11  (recovered)

  matrix(11,11) se_pi_full

  ' --- 10x10 estimated block: SE via boot_se column = c_index - 80 ---
  for !i = 1 to 10
    for !j = 1 to 10
      !bcol = c_idx_map(!i, !j) - 80
      se_pi_full(!i, !j) = boot_se_coef_symmetry_{%suff}(!bcol)
    next
  next

  ' --- Row 11: SE of pi_11,j for j=1..10 ---
  for !j = 1 to 10
    se_pi_full(11, !j) = boot_se_coef_symmetry_{%suff}(!ncoef_est + 2 + !j)
  next

  ' --- Column 11: SE of pi_i,11 for i=1..10 ---
  for !i = 1 to 10
    se_pi_full(!i, 11) = boot_se_coef_symmetry_{%suff}(!ncoef_est + 13 + !i)
  next

  ' --- pi_11,11 SE ---
  se_pi_full(11, 11) = boot_se_coef_symmetry_{%suff}(!ncoef_est + 13)

  ' --- Hicksian CPE SEs: SE(eps^H_ij) = SE(pi_ij) / w_i ---
  matrix(11,11) se_eps_h_full

  for !i = 1 to 11
    for !j = 1 to 11
      se_eps_h_full(!i, !j) = se_pi_full(!i, !j) / w_cpe(!i)
    next
  next


  '-----------------------------------------------------------
  ' 13.1.7: Export to CSV
  '-----------------------------------------------------------
  ' Change EViews default directory so simple filenames work (avoids space-in-path issues)
  cd {%default_dir}

  ' --- Compensated elasticity matrix CSV ---
  %tbl1 = "tbl_hcpe_comp_" + %suff
  table {%tbl1}

  {%tbl1}(1, 1) = "Category"
  for !j = 1 to 11
    {%tbl1}(1, !j+1) = cpe_cat_names(!j)
  next
  for !i = 1 to 11
    {%tbl1}(!i+1, 1) = cpe_cat_names(!i)
    for !j = 1 to 11
      {%tbl1}(!i+1, !j+1) = @str(eps_h_full(!i, !j))
    next
  next

  %fn1 = "hicksian_cpe_compensated_" + %suff + ".csv"
  {%tbl1}.save(t=csv) {%fn1}


  ' --- Compensated SE matrix CSV ---
  %tbl2 = "tbl_hcpe_se_comp_" + %suff
  table {%tbl2}

  {%tbl2}(1, 1) = "Category"
  for !j = 1 to 11
    {%tbl2}(1, !j+1) = cpe_cat_names(!j)
  next
  for !i = 1 to 11
    {%tbl2}(!i+1, 1) = cpe_cat_names(!i)
    for !j = 1 to 11
      {%tbl2}(!i+1, !j+1) = @str(se_eps_h_full(!i, !j))
    next
  next

  %fn2 = "hicksian_cpe_se_compensated_" + %suff + ".csv"
  {%tbl2}.save(t=csv) {%fn2}


next  ' End sample loop


'-----------------------------------------------------------
' 13.2: Restore full sample
'-----------------------------------------------------------
smpl @all if year=2017 or year=2021

@uiprompt("Section 13 complete: Hicksian (compensated) CPE matrices exported to CSV." _
  + @chr(13) + "Files: hicksian_cpe_compensated_{pooled,low_exp,high_exp}.csv" _
  + @chr(13) + "       hicksian_cpe_se_compensated_{pooled,low_exp,high_exp}.csv")



'===========================================================
' SECTION 14: MARSHALLIAN (UNCOMPENSATED) CROSS-PRICE ELASTICITY MATRIX EXPORT
'===========================================================
' Exports full 11x11 Marshallian CPE matrices and bootstrap SEs
' from symmetry-restricted SUR estimation to CSV files
'
' For three samples: Low Expenditure, High Expenditure, Pooled
'
' Slutsky equation (elasticity form):
'   eps^M_ij = eps^H_ij - eta_i * w_j
' Where:
'   eps^H_ij = pi_ij / w_i          (Hicksian compensated CPE)
'   eta_i    = 1 + beta_i / w_i     (income elasticity)
'   w_j      = mean budget share of good j
'
' Bootstrap SEs: Computed from stored boot_coefs_symmetry_{suffix}
' matrix (saved in Section 7.2.4.5). For each replication, reconstruct
' eta^b_i and eps^M,b_ij via pure arithmetic (no re-estimation).
' SE = standard deviation across replications.
'
' Output files (6 total):
'   marshallian_cpe_uncompensated_{sample}.csv      - 11x11 elasticity matrix
'   marshallian_cpe_se_uncompensated_{sample}.csv   - 11x11 bootstrap SE matrix
' where {sample} = low_exp, high_exp, pooled


'-----------------------------------------------------------
' 14.0: Setup
'-----------------------------------------------------------
' Reuses c_idx_map and cpe_cat_names from Section 13.0

' Sample configuration (same as Section 13)
!n_mcpe_samples = 3

svector(!n_mcpe_samples) mcpe_suff
svector(!n_mcpe_samples) mcpe_sysname

mcpe_suff(1) = "low_exp"
mcpe_suff(2) = "high_exp"
mcpe_suff(3) = "pooled"

mcpe_sysname(1) = "Rot_GLS_symmetry_homog_low_exp"
mcpe_sysname(2) = "Rot_GLS_symmetry_homog_high_exp"
mcpe_sysname(3) = "Rot_GLS_symmetry_homog_pooled"


'-----------------------------------------------------------
' 14.1: Loop over samples - build and export Marshallian CPE matrices
'-----------------------------------------------------------

for !s = 1 to !n_mcpe_samples

  '-----------------------------------------------------------
  ' 14.1.1: Set sample
  '-----------------------------------------------------------
  if !s = 1 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  endif
  if !s = 2 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
  endif
  if !s = 3 then
    smpl @all if year=2017 or year=2021
  endif

  %msuff = mcpe_suff(!s)
  %msys  = mcpe_sysname(!s)


  '-----------------------------------------------------------
  ' 14.1.2: Re-estimate SUR to set c() coefficients
  '-----------------------------------------------------------
  {%msys}.sur

  !ncoef_est = {%msys}.@ncoefs


  '-----------------------------------------------------------
  ' 14.1.3: Compute mean budget shares for current sample
  '-----------------------------------------------------------
  vector(11) w_mcpe
  w_mcpe(1)  = @mean(staples_w)
  w_mcpe(2)  = @mean(meat_w)
  w_mcpe(3)  = @mean(fish_w)
  w_mcpe(4)  = @mean(milk_w)
  w_mcpe(5)  = @mean(oils_w)
  w_mcpe(6)  = @mean(fruits_w)
  w_mcpe(7)  = @mean(vegetables_w)
  w_mcpe(8)  = @mean(other_w)
  w_mcpe(9)  = @mean(sweets_w)
  w_mcpe(10) = @mean(beverages_w)
  w_mcpe(11) = @mean(alcohol_w)


  '-----------------------------------------------------------
  ' 14.1.4: Compute income elasticities for all 11 goods
  ' Formula: eta_i = 1 + beta_i / w_i
  '-----------------------------------------------------------
  vector(11) beta_mcpe
  beta_mcpe(1)  = c(11)
  beta_mcpe(2)  = c(12)
  beta_mcpe(3)  = c(13)
  beta_mcpe(4)  = c(14)
  beta_mcpe(5)  = c(15)
  beta_mcpe(6)  = c(16)
  beta_mcpe(7)  = c(17)
  beta_mcpe(8)  = c(18)
  beta_mcpe(9)  = c(19)
  beta_mcpe(10) = c(20)
  ' Recover Alcohol via adding-up: SUM(beta_i) = 0
  beta_mcpe(11) = -(c(11) + c(12) + c(13) + c(14) + c(15) + c(16) + c(17) + c(18) + c(19) + c(20))

  vector(11) eta_mcpe
  for !i = 1 to 11
    eta_mcpe(!i) = 1 + beta_mcpe(!i) / w_mcpe(!i)
  next


  '-----------------------------------------------------------
  ' 14.1.5: Build full 11x11 Slutsky (pi) coefficient matrix
  '-----------------------------------------------------------
  matrix(11,11) pi_full_m

  ' --- 10x10 estimated block from c() values ---
  for !i = 1 to 10
    for !j = 1 to 10
      !cidx = c_idx_map(!i, !j)
      pi_full_m(!i, !j) = c(!cidx)
    next
  next

  ' --- Row 11 (Alcohol): adding-up on columns ---
  for !j = 1 to 10
    !colsum = 0
    for !i = 1 to 10
      !colsum = !colsum + pi_full_m(!i, !j)
    next
    pi_full_m(11, !j) = -!colsum
  next

  ' --- Column 11: Slutsky symmetry pi_i,11 = pi_11,i ---
  for !i = 1 to 10
    pi_full_m(!i, 11) = pi_full_m(11, !i)
  next

  ' --- pi_11,11: homogeneity on row 11 ---
  !rowsum = 0
  for !j = 1 to 10
    !rowsum = !rowsum + pi_full_m(11, !j)
  next
  pi_full_m(11, 11) = -!rowsum


  '-----------------------------------------------------------
  ' 14.1.6: Build 11x11 Hicksian CPE matrix (intermediate)
  ' eps^H_ij = pi_ij / w_i
  '-----------------------------------------------------------
  matrix(11,11) eps_h_full_m

  for !i = 1 to 11
    for !j = 1 to 11
      eps_h_full_m(!i, !j) = pi_full_m(!i, !j) / w_mcpe(!i)
    next
  next


  '-----------------------------------------------------------
  ' 14.1.7: Compute 11x11 Marshallian (uncompensated) CPE matrix
  ' Slutsky equation: eps^M_ij = eps^H_ij - eta_i * w_j
  '-----------------------------------------------------------
  matrix(11,11) eps_m_full

  for !i = 1 to 11
    for !j = 1 to 11
      eps_m_full(!i, !j) = eps_h_full_m(!i, !j) - eta_mcpe(!i) * w_mcpe(!j)
    next
  next


  '-----------------------------------------------------------
  ' 14.1.8: Bootstrap SEs for Marshallian CPE
  '-----------------------------------------------------------
  ' Uses stored boot_coefs_symmetry_{suffix} matrix from Section 7.2.4.5
  ' For each replication: reconstruct eta^b and eps^M,b via pure arithmetic
  ' SE = standard deviation across replications
  '
  ' Boot coefs column mapping (same as Section 7.2.4):
  '   Cols 11..20:             beta_1..beta_10 (income coefficients)
  '   Cols 21..75:             c(101)..c(155) price coefs, col = c_index - 80
  '   Col  ncoef_est+2:        beta_11 (Alcohol income, recovered)
  '   Cols ncoef_est+3..+12:   pi_11,1..pi_11,10 (Alcohol row, recovered)
  '   Col  ncoef_est+13:       pi_11,11 (Alcohol own-price, recovered)
  '   Cols ncoef_est+14..+23:  pi_1,11..pi_10,11 (Alcohol column, recovered)

  !nboot_m = @rows(boot_coefs_symmetry_{%msuff})

  ' Storage for bootstrap Marshallian elasticities: nboot x 121 (11x11 flattened)
  matrix(!nboot_m, 121) boot_eps_m

  ' Pre-allocate working objects outside loop for performance
  vector(11) beta_b
  vector(11) eta_b
  matrix(11,11) pi_b

  for !r = 1 to !nboot_m

    ' --- Extract beta^b for goods 1..10 from cols 11..20 ---
    for !i = 1 to 10
      beta_b(!i) = boot_coefs_symmetry_{%msuff}(!r, !i + 10)
    next
    ' Recover beta^b_11 (Alcohol)
    beta_b(11) = boot_coefs_symmetry_{%msuff}(!r, !ncoef_est + 2)

    ' --- Compute eta^b_i = 1 + beta^b_i / w_i ---
    for !i = 1 to 11
      eta_b(!i) = 1 + beta_b(!i) / w_mcpe(!i)
    next

    ' --- Build 11x11 pi^b matrix ---

    ' 10x10 estimated block: col in boot_coefs = c_index - 80
    for !i = 1 to 10
      for !j = 1 to 10
        !bcol = c_idx_map(!i, !j) - 80
        pi_b(!i, !j) = boot_coefs_symmetry_{%msuff}(!r, !bcol)
      next
    next

    ' Row 11 (Alcohol): pi_11,j for j=1..10
    for !j = 1 to 10
      pi_b(11, !j) = boot_coefs_symmetry_{%msuff}(!r, !ncoef_est + 2 + !j)
    next

    ' pi_11,11
    pi_b(11, 11) = boot_coefs_symmetry_{%msuff}(!r, !ncoef_est + 13)

    ' Column 11: pi_i,11 for i=1..10
    for !i = 1 to 10
      pi_b(!i, 11) = boot_coefs_symmetry_{%msuff}(!r, !ncoef_est + 13 + !i)
    next

    ' --- Compute eps^M,b_ij = pi^b_ij / w_i - eta^b_i * w_j ---
    for !i = 1 to 11
      for !j = 1 to 11
        !col_idx = (!i - 1) * 11 + !j
        boot_eps_m(!r, !col_idx) = pi_b(!i, !j) / w_mcpe(!i) - eta_b(!i) * w_mcpe(!j)
      next
    next

  next  ' End bootstrap replication loop

  ' --- Compute SEs as column standard deviations ---
  matrix(11,11) se_eps_m_full

  for !i = 1 to 11
    for !j = 1 to 11
      !col_idx = (!i - 1) * 11 + !j
      se_eps_m_full(!i, !j) = @stdev(@columnextract(boot_eps_m, !col_idx))
    next
  next


  '-----------------------------------------------------------
  ' 14.1.9: Export to CSV
  '-----------------------------------------------------------
  cd {%default_dir}

  ' --- Uncompensated elasticity matrix CSV ---
  %tbl3 = "tbl_mcpe_" + %msuff
  table {%tbl3}

  {%tbl3}(1, 1) = "Category"
  for !j = 1 to 11
    {%tbl3}(1, !j+1) = cpe_cat_names(!j)
  next
  for !i = 1 to 11
    {%tbl3}(!i+1, 1) = cpe_cat_names(!i)
    for !j = 1 to 11
      {%tbl3}(!i+1, !j+1) = @str(eps_m_full(!i, !j))
    next
  next

  %fn3 = "marshallian_cpe_uncompensated_" + %msuff + ".csv"
  {%tbl3}.save(t=csv) {%fn3}


  ' --- Uncompensated SE matrix CSV ---
  %tbl4 = "tbl_mcpe_se_" + %msuff
  table {%tbl4}

  {%tbl4}(1, 1) = "Category"
  for !j = 1 to 11
    {%tbl4}(1, !j+1) = cpe_cat_names(!j)
  next
  for !i = 1 to 11
    {%tbl4}(!i+1, 1) = cpe_cat_names(!i)
    for !j = 1 to 11
      {%tbl4}(!i+1, !j+1) = @str(se_eps_m_full(!i, !j))
    next
  next

  %fn4 = "marshallian_cpe_se_uncompensated_" + %msuff + ".csv"
  {%tbl4}.save(t=csv) {%fn4}


next  ' End sample loop


'-----------------------------------------------------------
' 14.2: Restore full sample
'-----------------------------------------------------------
smpl @all if year=2017 or year=2021

@uiprompt("Section 14 complete: Marshallian (uncompensated) CPE matrices exported to CSV." _
  + @chr(13) + "Files: marshallian_cpe_uncompensated_{pooled,low_exp,high_exp}.csv" _
  + @chr(13) + "       marshallian_cpe_se_uncompensated_{pooled,low_exp,high_exp}.csv")


'===========================================================
'===========================================================
' SECTION 15: EXPORT DATA FOR COUNTRY-SPECIFIC ELASTICITIES
'===========================================================
'===========================================================
' Re-estimate symmetry+homogeneity restricted Rotterdam via SUR
' for three samples (low_exp, high_exp, pooled) and export:
'   1. Coefficient vectors (alpha, beta, pi_ij) per sample
'   2. Country-level budget shares with identifiers
'   3. Group-level mean budget shares per sample
'
' Output files:
'   symmetry_coefs_low_exp.csv
'   symmetry_coefs_high_exp.csv
'   symmetry_coefs_pooled.csv
'   country_budget_shares.csv
'   group_mean_shares.csv


'-----------------------------------------------------------
' 15.0: Setup
'-----------------------------------------------------------
cd {%default_dir}

' Commodity names
svector(11) exp_cat_names
exp_cat_names(1)  = "Staples"
exp_cat_names(2)  = "Meat"
exp_cat_names(3)  = "Fish"
exp_cat_names(4)  = "Milk"
exp_cat_names(5)  = "Oils"
exp_cat_names(6)  = "Fruits"
exp_cat_names(7)  = "Vegetables"
exp_cat_names(8)  = "Other"
exp_cat_names(9)  = "Sweets"
exp_cat_names(10) = "Beverages"
exp_cat_names(11) = "Alcohol"

' Build symmetric c() index map (same logic as Section 13)
matrix(10,10) c_idx_map15
for !i = 1 to 10
  !diag_c = 101 + 10*(!i-1) - (!i-2)*(!i-1)/2
  for !j = !i to 10
    c_idx_map15(!i, !j) = !diag_c + (!j - !i)
    c_idx_map15(!j, !i) = !diag_c + (!j - !i)
  next
next

' Sample configuration
!n_exp_samples = 3

svector(!n_exp_samples) exp_suff
svector(!n_exp_samples) exp_sysname
svector(!n_exp_samples) exp_label

exp_suff(1) = "low_exp"
exp_suff(2) = "high_exp"
exp_suff(3) = "pooled"

exp_sysname(1) = "Rot_GLS_symmetry_homog_low_exp"
exp_sysname(2) = "Rot_GLS_symmetry_homog_high_exp"
exp_sysname(3) = "Rot_GLS_symmetry_homog_pooled"

exp_label(1) = "Low Expenditure (Q1 & Q2)"
exp_label(2) = "High Expenditure (Q3 & Q4)"
exp_label(3) = "Pooled (2017 & 2021)"


'-----------------------------------------------------------
' 15.1: Loop over samples - re-estimate and export coefficients
'-----------------------------------------------------------
for !s = 1 to !n_exp_samples

  ' Set sample
  if !s = 1 then
    smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
  else
    if !s = 2 then
      smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
    else
      smpl @all if year=2017 or year=2021
    endif
  endif

  %esuff = exp_suff(!s)
  %esys = exp_sysname(!s)

  ' Re-estimate SUR to populate c() vector
  {%esys}.sur

  ' -------------------------------------------------------
  ' 15.1.1: Compute mean budget shares for this sample
  ' -------------------------------------------------------
  vector(11) w_mean_exp
  w_mean_exp(1)  = @mean(staples_w)
  w_mean_exp(2)  = @mean(meat_w)
  w_mean_exp(3)  = @mean(fish_w)
  w_mean_exp(4)  = @mean(milk_w)
  w_mean_exp(5)  = @mean(oils_w)
  w_mean_exp(6)  = @mean(fruits_w)
  w_mean_exp(7)  = @mean(vegetables_w)
  w_mean_exp(8)  = @mean(other_w)
  w_mean_exp(9)  = @mean(sweets_w)
  w_mean_exp(10) = @mean(beverages_w)
  w_mean_exp(11) = @mean(alcohol_w)

  ' -------------------------------------------------------
  ' 15.1.2: Extract coefficients and build export table
  ' -------------------------------------------------------
  ' Table layout:
  '   Row 1: header
  '   Row 2: alpha (intercepts) for 11 commodities
  '   Row 3: beta (income) for 11 commodities
  '   Rows 4-14: pi_ij (11x11 Slutsky matrix, row i)
  '   Row 15: mean budget shares (w_bar)
  '   Row 16: sample label

  %tbl_coef = "tbl_coefs_" + %esuff
  table {%tbl_coef}

  ' Header row
  {%tbl_coef}(1, 1) = "Parameter"
  for !j = 1 to 11
    {%tbl_coef}(1, !j+1) = exp_cat_names(!j)
  next

  ' Alpha (intercepts): c(1)-c(10), alcohol recovered
  {%tbl_coef}(2, 1) = "alpha"
  for !i = 1 to 10
    {%tbl_coef}(2, !i+1) = @str(c(!i), "g.15")
  next
  !alpha_alc = 0
  for !i = 1 to 10
    !alpha_alc = !alpha_alc - c(!i)
  next
  {%tbl_coef}(2, 12) = @str(!alpha_alc, "g.15")

  ' Beta (income): c(11)-c(20), alcohol recovered
  {%tbl_coef}(3, 1) = "beta"
  for !i = 1 to 10
    {%tbl_coef}(3, !i+1) = @str(c(10+!i), "g.15")
  next
  !beta_alc = 0
  for !i = 1 to 10
    !beta_alc = !beta_alc - c(10+!i)
  next
  {%tbl_coef}(3, 12) = @str(!beta_alc, "g.15")

  ' Full 11x11 Slutsky matrix (pi_ij)
  ' Build 10x10 from estimated coefficients
  matrix(11,11) pi_full_exp
  for !i = 1 to 10
    for !j = 1 to 10
      pi_full_exp(!i, !j) = c(c_idx_map15(!i, !j))
    next
  next

  ' Column 11: homogeneity on each estimated row
  for !i = 1 to 10
    !row_sum = 0
    for !j = 1 to 10
      !row_sum = !row_sum + pi_full_exp(!i, !j)
    next
    pi_full_exp(!i, 11) = -!row_sum
  next

  ' Row 11: adding-up on each column
  for !j = 1 to 10
    !col_sum = 0
    for !i = 1 to 10
      !col_sum = !col_sum + pi_full_exp(!i, !j)
    next
    pi_full_exp(11, !j) = -!col_sum
  next

  ' pi(11,11): homogeneity on alcohol row
  !row11_sum = 0
  for !j = 1 to 10
    !row11_sum = !row11_sum + pi_full_exp(11, !j)
  next
  pi_full_exp(11, 11) = -!row11_sum

  ' Write pi matrix rows to table
  for !i = 1 to 11
    {%tbl_coef}(!i+3, 1) = "pi_" + @str(!i)
    for !j = 1 to 11
      {%tbl_coef}(!i+3, !j+1) = @str(pi_full_exp(!i, !j), "g.15")
    next
  next

  ' Mean budget shares row
  {%tbl_coef}(15, 1) = "w_bar"
  for !j = 1 to 11
    {%tbl_coef}(15, !j+1) = @str(w_mean_exp(!j), "g.15")
  next

  ' Sample label row
  {%tbl_coef}(16, 1) = "sample"
  {%tbl_coef}(16, 2) = exp_label(!s)

  ' Export to CSV
  %fn_coef = "symmetry_coefs_" + %esuff + ".csv"
  {%tbl_coef}.save(t=csv) {%fn_coef}

next  ' End sample loop


'-----------------------------------------------------------
' 15.2: Export country-level budget shares
'-----------------------------------------------------------
smpl @all
smpl @all if year=2017 or year=2021

write(t=csv, s=current) "country_budget_shares.csv" CountryCode year quart_exppercapppp gdppercapppp staples_w meat_w fish_w milk_w oils_w fruits_w vegetables_w other_w sweets_w beverages_w alcohol_w


'-----------------------------------------------------------
' 15.3: Export group-level mean budget shares
'-----------------------------------------------------------
table tbl_group_means

tbl_group_means(1, 1) = "sample"
for !j = 1 to 11
  tbl_group_means(1, !j+1) = exp_cat_names(!j) + "_w_bar"
next

' Low expenditure means
smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q1" or quart_exppercapppp="Q2")
tbl_group_means(2, 1) = "low_exp"
tbl_group_means(2, 2)  = @str(@mean(staples_w), "g.15")
tbl_group_means(2, 3)  = @str(@mean(meat_w), "g.15")
tbl_group_means(2, 4)  = @str(@mean(fish_w), "g.15")
tbl_group_means(2, 5)  = @str(@mean(milk_w), "g.15")
tbl_group_means(2, 6)  = @str(@mean(oils_w), "g.15")
tbl_group_means(2, 7)  = @str(@mean(fruits_w), "g.15")
tbl_group_means(2, 8)  = @str(@mean(vegetables_w), "g.15")
tbl_group_means(2, 9)  = @str(@mean(other_w), "g.15")
tbl_group_means(2, 10) = @str(@mean(sweets_w), "g.15")
tbl_group_means(2, 11) = @str(@mean(beverages_w), "g.15")
tbl_group_means(2, 12) = @str(@mean(alcohol_w), "g.15")

' High expenditure means
smpl @all if (year=2017 or year=2021) and (quart_exppercapppp="Q3" or quart_exppercapppp="Q4")
tbl_group_means(3, 1) = "high_exp"
tbl_group_means(3, 2)  = @str(@mean(staples_w), "g.15")
tbl_group_means(3, 3)  = @str(@mean(meat_w), "g.15")
tbl_group_means(3, 4)  = @str(@mean(fish_w), "g.15")
tbl_group_means(3, 5)  = @str(@mean(milk_w), "g.15")
tbl_group_means(3, 6)  = @str(@mean(oils_w), "g.15")
tbl_group_means(3, 7)  = @str(@mean(fruits_w), "g.15")
tbl_group_means(3, 8)  = @str(@mean(vegetables_w), "g.15")
tbl_group_means(3, 9)  = @str(@mean(other_w), "g.15")
tbl_group_means(3, 10) = @str(@mean(sweets_w), "g.15")
tbl_group_means(3, 11) = @str(@mean(beverages_w), "g.15")
tbl_group_means(3, 12) = @str(@mean(alcohol_w), "g.15")

' Pooled means
smpl @all if year=2017 or year=2021
tbl_group_means(4, 1) = "pooled"
tbl_group_means(4, 2)  = @str(@mean(staples_w), "g.15")
tbl_group_means(4, 3)  = @str(@mean(meat_w), "g.15")
tbl_group_means(4, 4)  = @str(@mean(fish_w), "g.15")
tbl_group_means(4, 5)  = @str(@mean(milk_w), "g.15")
tbl_group_means(4, 6)  = @str(@mean(oils_w), "g.15")
tbl_group_means(4, 7)  = @str(@mean(fruits_w), "g.15")
tbl_group_means(4, 8)  = @str(@mean(vegetables_w), "g.15")
tbl_group_means(4, 9)  = @str(@mean(other_w), "g.15")
tbl_group_means(4, 10) = @str(@mean(sweets_w), "g.15")
tbl_group_means(4, 11) = @str(@mean(beverages_w), "g.15")
tbl_group_means(4, 12) = @str(@mean(alcohol_w), "g.15")

tbl_group_means.save(t=csv) "group_mean_shares.csv"


'-----------------------------------------------------------
' 15.4: Restore sample and completion message
'-----------------------------------------------------------
smpl @all if year=2017 or year=2021

@uiprompt("Section 15 complete: Data exported for country-specific elasticities." _
  + @chr(13) + "Files exported:" _
  + @chr(13) + "  symmetry_coefs_{low_exp,high_exp,pooled}.csv  (coefficients)" _
  + @chr(13) + "  country_budget_shares.csv  (country-level shares)" _
  + @chr(13) + "  group_mean_shares.csv  (group mean shares)")


'===========================================================
'===========================================================
' SECTION 16: EXPORT data for downstream processing of price/expenditure indices
'===========================================================
'===========================================================
' Exports a country-year panel of the price/expenditure
' indices alongside population, for downstream processing.
'
' Output file:
'   logM_logP_logMP_pop.csv
'
' Columns exported:
'   CountryCode          - ISO-3 country code
'   year                 - Survey year (2017 or 2021)
'   logM                 - Log total food expenditure
'   logP                 - Divisia log price index
'   logMP                - Log real food expenditure (logM - logP)
'   pop                  - Population

'-----------------------------------------------------------
' 16.1: Set sample (pooled 2017 & 2021) and export
'-----------------------------------------------------------
smpl @all if year=2017 or year=2021

write(t=csv, s=current) "other_data.csv" CountryCode year logM logP logMP pop

'-----------------------------------------------------------
' 16.2: Restore sample and completion message
'-----------------------------------------------------------
smpl @all if year=2017 or year=2021

@uiprompt("Section 16 complete: logM / logP / logMP / pop panel exported." _
  + @chr(13) + "File: other_data.csv" _
  + @chr(13) + "Columns: CountryCode, year, logM, logP, logMP, pop")


