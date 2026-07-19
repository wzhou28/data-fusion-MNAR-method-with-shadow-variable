library (dplyr)
library(data.table) 
library(mice)
library(tidyr)
library(ks)
library(expm)
library(dplyr)
library(mgcv)
library(calculus)
library(cubature)
library(optiSolve)
library(stringi)
library(densratio)
library(weights)
library(matrixStats)
library(mice)
library(doParallel)
library(tibble)
library(dplyr)
library(tidygeocoder)
library(MASS)
library(infer)


set.seed(12345)

# J <- 3
J <- 5 #number of polynomial basis functions
# B <- 50
B <- 100
k <- 50 #number of imputations
# kk <- 1000 #number of imputed Y for extension 2
delta0 <- 2


data1 <- list()
summary <- list()
test2 <- list()
miiii <- matrix(rep(list()),nrow = 1000, ncol =10)


##########################################################################################################################################
# data <- COVID.19_Case_Surveillance_Public_Use_Data_with_Geography_20250330
# saveRDS(data, file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/cdc_original_data.rds")
# remove(data)
# remove(COVID.19_Case_Surveillance_Public_Use_Data_with_Geography_20250330)
data <- readRDS("/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/cdc_original_data.rds")

#limit state
#选一个race missing%低一点的州？

#apply inclusion criteria
data_1 <- subset(data, res_state=="MA" & substr(data$case_month, start = 1, stop = 7)=="2020-05" &
                       # substr(data$case_month, start = 1, stop = 4)=="2020" & 
                       (is.na(age_group)==FALSE & age_group!="Missing" & age_group!="Unknown") &
                       (is.na(sex)==FALSE & sex!="Missing" & sex!="Unknown") &
                       (is.na(res_county)==FALSE & res_county!="Missing" & res_county!="Unknown") &
                        current_status=="Laboratory-confirmed case",
                 select=c("case_month","res_state","res_county","county_fips_code","age_group","sex","race",
                          "hosp_yn", "exposure_yn", "underlying_conditions_yn"))
colnames(data_1)[2:5] <- c("state","county","zip","age")
colnames(data_1)[8:10] <- c("hosp","exposure","risk")

data_2 <- subset(data, res_state=="MA" & substr(data$case_month, start = 1, stop = 7)=="2023-12" &
                   # substr(data$case_month, start = 1, stop = 4)=="2023" & 
                   (is.na(age_group)==FALSE & age_group!="Missing" & age_group!="Unknown") &
                   (is.na(sex)==FALSE & sex!="Missing" & sex!="Unknown") &
                   (is.na(res_county)==FALSE & res_county!="Missing" & res_county!="Unknown") &
                   current_status=="Laboratory-confirmed case",
                 select=c("case_month","res_state","res_county","county_fips_code","age_group","sex","race",
                          "hosp_yn", "exposure_yn", "underlying_conditions_yn"))
colnames(data_2)[2:5] <- c("state","county","zip","age")
colnames(data_2)[8:10] <- c("hosp","exposure","risk")

#recode age and sex and zip
data_1 %>% dplyr::count(age)
data_1$age <- ifelse(data_1$age == "0 - 17 years", yes = 1, 
                     no = ifelse(data_1$age == "18 to 49 years", yes = 2, 
                                 no = ifelse(data_1$age == "50 to 64 years", yes= 3, no = 4)))
data_1 %>% dplyr::count(sex)
data_1$sex <- ifelse(data_1$sex == "Female", yes = 1, no = 2)

data_1$zip <- ifelse(substr(data_1$zip, start = 3, stop = 3)=="0", substr(data_1$zip, start = 4, stop = 5), substr(data_1$zip, start = 3, stop = 5))
# data_1 %>% dplyr::count(zip)


data_2 %>% dplyr::count(age)
data_2$age <- ifelse(data_2$age == "0 - 17 years", yes = 1, 
                     no = ifelse(data_2$age == "18 to 49 years", 2, 
                                 ifelse(data_2$age == "50 to 64 years", 3, 4)))
data_2 %>% dplyr::count(sex)
data_2$sex <- ifelse(data_2$sex == "Female", yes = 1, no = 2)

data_2$zip <- ifelse(substr(data_2$zip, start = 3, stop = 3)=="0", substr(data_2$zip, start = 4, stop = 5), substr(data_2$zip, start = 3, stop = 5))
# data_2 %>% dplyr::count(zip)

#recode race and hosp
data_1 %>% dplyr::count(race)
# data_1 <- subset(data_1, race %in% c("Asian","Black","White","Missing","Unknown",NA)) #exclude 55 and 254 for these two categories
data_1$race <- ifelse(data_1$race == "Asian", yes = 1, 
                     no = ifelse(data_1$race == "Black", yes = 2, 
                                 no = ifelse(data_1$race == "White", yes= 3, 
                                             no = ifelse(data_1$race %in% c("Multiple/Other","American Indian/Alaska Native"), yes = 4, no = NA))))
              #missing race includes 3 categories: Missing, Unknown, NA
# data_1$race2 <- ifelse(data_1$race==2,1,0) #only consider black vs. non-black
data_1$race2 <- ifelse(data_1$race==3,1,0) #only consider white vs. non-white
data_1$R1 <- ifelse(is.na(data_1$race) == TRUE, yes = 0, no = 1) 

data_1 %>% dplyr::count(hosp)
data_1$hosp <- ifelse(data_1$hosp == "Yes", yes = 1, 
                      no = ifelse(data_1$hosp == "No", yes = 0, no = NA))
               #missing hosp includes 2 categories: Missing, Unknown
data_1$R0 <- ifelse(is.na(data_1$hosp) == TRUE, yes = 0, no = 1) 


data_2 %>% dplyr::count(race)
# data_2 <- subset(data_2, race %in% c("Asian","Black","White","Missing","Unknown",NA)) #exclude 116 for multiple/other
data_2$race <- ifelse(data_2$race == "Asian", yes = 1, 
                      no = ifelse(data_2$race == "Black", yes = 2, 
                                  no = ifelse(data_2$race == "White", yes= 3, 
                                              no = ifelse(data_2$race %in% c("Multiple/Other","American Indian/Alaska Native"), yes = 4, no = NA))))
               #missing race includes 3 categories: Missing, Unknown, NA
# data_2$race2 <- ifelse(data_2$race==2,1,0) #only consider black vs. non-black
data_2$race2 <- ifelse(data_2$race==3,1,0) #only consider white vs. non-white
data_2$R1 <- ifelse(is.na(data_2$race) == TRUE, yes = 0, no = 1) 

data_2 %>% dplyr::count(hosp)
data_2$hosp <- ifelse(data_2$hosp == "Yes", yes = 1, 
                      no = ifelse(data_2$hosp == "No", yes = 0, no = NA))
               #missing hosp includes 2 categories: Missing, Unknown
data_2$R0 <- ifelse(is.na(data_2$hosp) == TRUE, yes = 0, no = 1) 


#不确定“comorbidity” (“risk”) 的blank到底是No还是missing，所以就不用了
data_1 <- data_1[, -c(9,10)]
data_2 <- data_2[, -c(9,10)]

#removing zip that only in data_2 while not in data_1
data_22 <- subset(data_2, zip %in% sort(intersect(unique(data_1$zip),unique(data_2$zip)),decreasing=FALSE))
# sort(c(unique(data_1$zip)), decreasing=FALSE)
# sort(c(unique(data_2$zip)), decreasing=FALSE)

n1 <- length(data_1$case_month)
n2 <- length(data_22$case_month)


#add 经度纬度for each county (in continuous sense), 
#mainly used for extrapolating certain prob of f(zip,age,sex) when imputing race below, NOT for final step of solving integral
countylist <- c(paste(unique(data_1$county),"County",sep=" "))
county_data <- data.frame(county_name = countylist, state_name = c(rep("MA",length(countylist))),
                          stringsAsFactors = FALSE)
geocoded_data <- geocode(county_data, county = county_name, state = state_name, method = "osm")
#scale to [0,1] 
scalezip <- function(x){(x-min(x))/(max(x)-min(x))}
geocoded_data$lat_s <- scalezip(geocoded_data$lat)
geocoded_data$long_s <- scalezip(geocoded_data$long)
geocoded_data$county <-  c(unique(data_1$county))
geocoded_data2 <- geocoded_data[,5:7]

#preliminary
#missing data by community: is it that poor community have higher missing%???
# data_1 %>% dplyr::count(R0,R1)
# data_2 %>% dplyr::count(R0,R1)
# 
# tab <- data_1 %>% dplyr::count(county,R1)
# tab1 <- group_by(tab, county) %>% mutate(percent = n/sum(n))
# tab1$percent <- round(tab1$percent,2)
# tab1 <- subset(tab1, R1==0 & n >100)
# tab1 <- subset(tab1, R1==0 )
# tab <- data_1 %>% dplyr::count(county,R0)
# tab1 <- group_by(tab, county) %>% mutate(percent = n/sum(n))
# tab1$percent <- round(tab1$percent,2)
# tab1 <- subset(tab1, R0==0 & n >100)
# tab1 <- subset(tab1, R0==0 )
# tab1 <- tab1[order(tab1$percent, decreasing=TRUE),]
# # tab1$rank <- c(17,20,25,7,6,5,15,22,14,11,8,2,3,16,9,27,4,12,1,13,10)
# # summary(lm(percent~rank,data=tab1))
# 
# 
# tabb <- data_2 %>% dplyr::count(county,R1)
# tabb1 <- group_by(tabb, county) %>% mutate(percent = n/sum(n))
# tabb1$percent <- round(tabb1$percent,2)
# # tabb1 <- subset(tabb1, R1==0 & county %in% intersect(unique(tab1$county),unique(data_2$county)) & n>30)
# tabb1 <- subset(tabb1, R1==0 & n >100)
# tabb1 <- subset(tabb1, R1==0 )
# tabb1 <- tabb1[order(tabb1$percent, decreasing=TRUE),]
# # tabb1$rank <- c(17,27,16,14,15,8,11,20,6,5,7,12,13,2,9,3,1,4,10)
# # summary(lm(percent~rank,data=tabb1))

##########################################################################################################################
#bootstrap both data_1 and data_2
# imps <- bootImpute(test_1, impM, nBoot=500, nImp=1, M=1, seed=564764)
#################################################################################################################
#estimation
#extension 2: impute race in R=(0,0) and (1,0)
#for R=(0,0)
#LHS f(zip,race,R0=0,R1=0,S=0): =f(zip,S=0)*f(race|zip,S=1) - (f(zip,race,R=(1,0),S=0)+f(zip,race,R=(1,1),S=0)+f(zip,race,R=(0,1),S=0))

#这边impute race有三种思路：
#1.不用hosp 那么也就不用关心hosp是不是MAR了 2.用hosp，那么也就要要求hosp也是MAR，就需要用MICE impute hosp和race
#3.假设f(race|zip) among cases不随时间发生改变，那我们就直接去最新的一些official summary stat去拿这个信息
#4.直接假设MCAR
#impute race in S=1 first (another approach is just to use some official summary stat on f(race|zip) among cases)
data_22$ID <- seq(1,n2,by=1)
data_22 <- data_22[order(data_22$zip,data_22$age,data_22$sex,data_22$race,data_22$R0),] #use original 4 categories of race
kkk <- 1 #we don't need MI, just single imputation

#1.不用hosp impute race (i.e., assume only race is MAR, and hosp MNAR)
#impute race stratified by zip (another way is to directly include interaction of sex*zip and age*zip, but a bit hard to code for categorical in MICE... so we just impute stratified by zip)
#注意 即便race是MAR 也只表示zip跟R1没关系的 即不stratify zip跟stratify zip结果应该是一样的，但是并不是说race和zip没关系 所以impute race总是需要zip的
# temp <- subset(data_22,select=c("zip","age","sex","R0","race")) #use original 4 categories of race
temp <- subset(data_22,select=c("zip","age","sex","R0","race2")) #use only 2 categories of race2
# temp <- subset(data_22,select=c("zip","age","sex","R0","R1","race"))
temp$zip = as.factor(temp$zip)
# temp$race = as.factor(temp$race)
temp$race2 = as.factor(temp$race2)
temp$age = as.factor(temp$age)
temp$sex = as.factor(temp$sex)
temp$R0 = as.factor(temp$R0)

#直接做mice，坏处是没有考虑interaction 而是假设given某一个zip后 age和sex对race的effect是homogenous的
# mi <- mice(data = temp, m=k, method = c("polyreg")) #impute without hosp
# temp$race_r <- complete(mi, 1)$race
# temp %>% dplyr::count(race, race_r)
# temp %>% dplyr::count(zip, age, sex, R0, race, race_r)
# temp$age.zip <- interaction(temp$age, temp$zip)
# temp$sex.zip <- interaction(temp$sex, temp$zip)

#注意，如果每个zip分别做impute的话（如下），好处是相当于考虑了age*zip, sex*zip这些interaction，即age和sex可以by zip的对race做impute，
#但是坏处会出现一些zip里race不被impute的现象，所以就直接整体impute了 如上
listzip <- unique(data_22$zip)
temppp <- temp[1,-1]
colnames(temppp)[4] <- c("race") 
temppp$race_r <- NA
temppp$zip <- NA
for (z in 1:length(listzip)){
  tempp <- subset(temp, zip==listzip[z])
  tempp <- tempp[,-1]
  colnames(tempp)[4] <- c("race") 
  
  if (sum(is.na(tempp$race)) ==0){
    tempp$race_r <- tempp$race
    tempp$zip <- listzip[z]
    temppp <- rbind(temppp, tempp)
  }else{
    #有些zip里全都是NA MICE是跑不起来的，这种就简单的random select了
    # if (sum(is.na(tempp$race))==length(tempp$age)) tempp$race_r <- rbinom(length(tempp$age),1,0.5)
    
    mi <- mice(data = tempp, m=kkk, method = c("polyreg")) #impute without hosp
    tempp$race_r <- complete(mi, 1)$race
    
    #针对一些zip的mice跑不起来的问题(报错，constant: race)，跑不出来的原因是，这个zip里没有missing的那部分race本身没有任何var，例如zip=05里 race都=3，那么就没办法fit出来race的model
    #解决方案就是粗暴的把这些zip里所有missing race都impute成一种race
    impp <- unique(subset(tempp, is.na(race)==FALSE)$race)
    if (length(subset(tempp,is.na(race_r))$age) >0) {
      for (i in 1:length(tempp$age)){
        if (is.na(tempp$race[i])==TRUE) tempp$race_r[i] <- impp
      }
    }
    tempp$zip <- listzip[z]
    # head(mi$loggedEvents)
    # for (kk in 1:k){
    #   tempp[,4+kk] <- complete(mi, kk)$race
    #   # tt[,7+kk] <- complete(mi, kk)$race
    # }
    # fun <- function(x){
    #   imp <- c(x)
    #   as.numeric(names(table(imp))[which.max(table(imp))])
    # }
    # tt$race_r <- apply(tt[,7:26], 1, fun)
    # tempp$race_r <- apply(tempp[,8:27], 1, fun)
    # tempp$race_r <- apply(tempp[,7:26], 1, fun) #impute with the race that occurs most frequently
    # tempp %>% dplyr::count(age, sex, R1, race_r)
    # tt %>% dplyr::count(age, sex, R1, race_r)
    # tempp %>% dplyr::count(age, sex, race, race_r)
    temppp <- rbind(temppp, tempp)
  }
}
temppp <- temppp[-1,]
data_22$race_imp1 <- temppp$race_r
# data_22 %>% dplyr::count(race, race_imp1)
# data_22 %>% dplyr::count(zip, age, sex, R0, race, race_imp1)
# data_22 %>% dplyr::count(race2, race_imp1)
# tem <- subset(data_22,zip=="77")
# data_22 %>% dplyr::count(zip, age, sex, R0, race2, race_imp1)
# temp <- cbind(temp, age.zip = NA, sex.zip=NA)
# temp$age.zip = as.factor(temp$age.zip)
# temp$sex.zip = as.factor(temp$sex.zip)
# ini <- mice(data=temp, max = 0, print = FALSE, method = c("polyreg"))
# ini <- mice(data=temp, max = 0, print = FALSE)
# meth <- ini$meth
# meth["age.zip"] <- "~I(age*zip)"
# meth["sex.zip"] <- "~I(sex*zip)"
# pred <- ini$pred
# # pred[c("age", "zip"), "age.zip"] <- 0 
# # pred[c("sex", "zip"), "sex.zip"] <- 0 
# pred[c("race"), "age.zip"] <- 1
# pred[c("race"), "sex.zip"] <- 1
# mi <- mice(temp, meth = meth, pred = pred, method = c("polyreg"))


#2.impute with hosp (i.e., assume both race and hosp are MAR)
# temp <- subset(data_22,select=c("zip","age","sex","R0","hosp","race"))
temp <- subset(data_22,select=c("zip","age","sex","R0","hosp","race2"))
temp$zip = as.factor(temp$zip)
# temp$race = as.factor(temp$race)
temp$race2 = as.factor(temp$race2)
temp$age = as.factor(temp$age)
temp$sex = as.factor(temp$sex)
temp$R0 = as.factor(temp$R0)
temp$hosp = as.factor(temp$hosp)

# listzip <- unique(data_22$zip)
temppp <- temp[1,-1]
colnames(temppp)[5] <- c("race") 
temppp$race_r <- NA
temppp$zip <- NA
for (z in 1:length(listzip)){
  # temp$ID <- data_22$ID
  tempp <- subset(temp, zip==listzip[z])
  tempp <- tempp[,-1]
  colnames(tempp)[5] <- c("race") 
  
  if (sum(is.na(tempp$race)) ==0){
    tempp$race_r <- tempp$race
    tempp$zip <- listzip[z]
    temppp <- rbind(temppp, tempp)
  }else{
  #有些zip里全都是NA MICE是跑不起来的，这种就简单的random select了
  # if (sum(as.numeric(tempp$R0)-1)==0) tempp$race_r <- rbinom(length(tempp$age),1,0.5)
  
  mi <- mice(data = tempp, m=kkk, method = c("","","","logreg","polyreg")) #impute without hosp
  tempp$race_r <- complete(mi, 1)$race
  impp <- unique(subset(tempp, is.na(race)==FALSE)$race)
  if (length(subset(tempp,is.na(race_r))$age) >0) {
    for (i in 1:length(tempp$age)){
      if (is.na(tempp$race[i])==TRUE) tempp$race_r[i] <- impp
    }
  }
  tempp$zip <- listzip[z]
  temppp <- rbind(temppp, tempp)
  }
}
temppp <- temppp[-1,]
data_22$race_imp2 <- temppp$race_r
# data_22 %>% dplyr::count(race, race_imp2)
# data_22 %>% dplyr::count(zip, age, sex, R0, race, race_imp2)
# data_22 %>% dplyr::count(zip, age, sex, R0, hosp,race, race_imp2)

#3.impute under MCAR

# data_22 %>% dplyr::count(race, race_imp1, race_imp2)
# data_22 %>% dplyr::count(race2, race_imp1, race_imp2)

#is it really MAR? but hosp still missing in data_22...
# summary(glm(R1 ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp1)+factor(hosp),family=binomial(link='logit'), data=data_22))
# summary(glm(R1 ~long_s+lat_s+factor(race_imp1),family=binomial(link='logit'), data=data_22))
# summary(glm(R1 ~factor(race_imp1),family=binomial(link='logit'), data=data_22))


#note, different imputation of race_imp in data_2 causes later on fluctuation when imputing race in data_1 (via different kde0, kde1 ...), 
#and ultimately causes fluctuation in estimating final mean of hospitalization rate.

#########################################################################################################
# geocoded_data$lat_s2 <- round(geocoded_data$lat_s*100,0) #convert to integer
# geocoded_data$long_s2 <- round(geocoded_data$long_s*100,0) #convert to integer
#Cantor Pairing Function (for integer only)
# geocoded_data$can <- (geocoded_data$lat_s+geocoded_data$long_s+1)*(geocoded_data$lat_s+geocoded_data$long_s)/2 +geocoded_data$long_s
# geocoded_data$can <- (geocoded_data$lat_s2+geocoded_data$long_s2+1)*(geocoded_data$lat_s2+geocoded_data$long_s2)/2 +geocoded_data$long_s2
# geocoded_data$can_s <- scalezip(geocoded_data$can)
# library(datawizard)
# geocoded_data$lat_s <-rescale(geocoded_data$lat, to = c(-1, 1))
# library(EnvStats)
# # epdfPlot(as.numeric(geocoded_data$lat), epdf.col = "red")
# epdfPlot(as.numeric(geocoded_data$lat_s), epdf.col = "red")
# # epdfPlot(as.numeric(geocoded_data$long), epdf.col = "red")
# epdfPlot(as.numeric(geocoded_data$long_s), epdf.col = "red")
# # epdfPlot(as.numeric(geocoded_data$can_s), epdf.col = "red")

# geocoded_data2 <- geocoded_data[,c(5:7,8,11)]
data_1 <- merge(x=data_1,y=geocoded_data2, 
                by=c("county"), all.x=TRUE)
data_22 <- merge(x=data_22,y=geocoded_data2,
                by=c("county"), all.x=TRUE)
# data_1 <- data_1[,1:11]
# data_22 <- data_22[,1:14]

data_1_true <- data_1
data_22_true <- data_22
# saveRDS(data_1_true, file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data_1_true.rds")
# saveRDS(data_22_true, file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data_22_true.rds")


# data_1 <- data_1_true
# data_22 <- data_22_true

# freq <- data_1 %>% dplyr::count(R0)
# group_by(freq) %>% mutate(percent = n/sum(n))
# freq <- data_1 %>% dplyr::count(R1)
# group_by(freq) %>% mutate(percent = n/sum(n))
# freq <- data_1 %>% dplyr::count(R0,R1)
# group_by(freq) %>% mutate(percent = n/sum(n))
# freq <- data_22 %>% dplyr::count(R0)
# group_by(freq) %>% mutate(percent = n/sum(n))
# freq <- data_22 %>% dplyr::count(R1)
# group_by(freq) %>% mutate(percent = n/sum(n))
# freq <- data_22 %>% dplyr::count(R0,R1)
# group_by(freq) %>% mutate(percent = n/sum(n))


##############################################################################################################
data_1_true <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data_1_true.rds")
data_22_true <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data_22_true.rds")

#bootstrap only data_1
#replicate for true data_1
data_1_s <- data_1_true
data_1_s$race <- ifelse(is.na(data_1_s$race)==TRUE,9999,data_1_s$race)
data_1_s$race2 <- ifelse(is.na(data_1_s$race2)==TRUE,9999,data_1_s$race2)
data_1_s$hosp <- ifelse(is.na(data_1_s$hosp)==TRUE,9999,data_1_s$hosp)



registerDoParallel(cores=3)
start.time <- Sys.time()
#bootstrap based on data_1_s
for (b in 1:500){
if ((b <100 & b %% 5 ==0) | b %% 20 ==0) {print(paste("sample", b, "is being processed"))}
data_1_bs <- generate(data_1_s, reps = 1, type = "bootstrap") #serve as the fixed "true" data_1 for each bootstrap (each bootstrap has 10 analyses)
data_1_bs$race <- ifelse(data_1_bs$race==9999, NA, data_1_bs$race)
data_1_bs$race2 <- ifelse(data_1_bs$race2==9999, NA, data_1_bs$race2)
data_1_bs$hosp <- ifelse(data_1_bs$hosp==9999, NA, data_1_bs$hosp)

#each "true" data_1 (i.e., bootstrapped data_1_bs) will be analyzed 10 times
summary_coef <- data.frame(sample=NA,data=NA, mu=NA,sd=NA,mu_se=NA,diff=NA,
                           hosp_r01=NA,hosp_r02=NA,hosp_r03=NA,hosp_r11=NA,hosp_r12=NA,hosp_r13=NA)

# data_1_bs <- data_1_true
# data_1 <- data_1_bs[,c(4:14,2,3,1,15)]
# data_1 <- data_1_bs
# data_22 <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data_22_true.rds")

for (t in 1:10){
data_1 <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data_1_true.rds")
data_22 <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data_22_true.rds")
  
#   
# data_1 <- data_1_bs[,-1]
# # data_1 <- data1[[b]]
# data_22 <- data_22_true

#imputation step:
#for R=(0,0)
#could use different imputation basis: 1.f(zip,race) 2.f(zip,race,age,sex) -more detailed???
#LHS f(zip,race,age,sex,R0=0,R1=0,S=0): =f(zip,age,sex,S=0)*f(race|zip,age,sex,S=1) - (f(zip,age,sex,race,R=(1,0),S=0)+f(zip,age,sex,race,R=(1,1),S=0)+f(zip,age,sex,race,R=(0,1),S=0))
#LHS f(zip,race,R0=0,R1=0,S=0): =f(zip,S=0)*f(race|zip,S=1) - (f(zip,race,R=(1,0),S=0)+f(zip,race,R=(1,1),S=0)+f(zip,race,R=(0,1),S=0))

#f(zip,race,age,sex,R0=0,R1=0,S=0): =f(zip,age,sex,S=0)*f(race|zip,age,sex,S=1) 
#                                    - [f(zip,age,sex,race,R0=1,S=0)+f(zip,age,sex,race,R=(0,1),S=0)]
# pseudo <- data.frame(ID=1:(length(unique(data_1$age))*length(unique(data_1$sex))*(length(unique(data_1$race))-1)*length(unique(data_1$zip))),
#                      zip=NA,sex=NA,age=NA,race=NA)
pseudo <- data.frame(ID=1:(length(unique(data_1$age))*length(unique(data_1$sex))*(length(unique(data_1$race2))-1)*length(unique(data_1$zip))),
                     zip=NA,sex=NA,age=NA,race=NA)
# pseudo[,2:5] <- crossing(unique(data_1$zip),unique(data_1$sex),unique(data_1$age),
#                          unique(subset(data_1, is.na(race)==FALSE)$race))
pseudo[,2:5] <- crossing(unique(data_1$zip),unique(data_1$sex),unique(data_1$age),
                         unique(subset(data_1, is.na(race2)==FALSE)$race2))
pseudo <- pseudo[,-1]
cc <- unique(subset(data_1,select=c("zip","long_s","lat_s")))
pseudo <- merge(x=pseudo,y=cc, 
                by=c("zip"), all.x=TRUE)
pseudo <- pseudo[order(pseudo$zip,pseudo$sex,pseudo$age,pseudo$race),]


#1.f(zip,age,sex,S=0) or f(zip,age,sex|S=0)*f(S=0) (S=0 means primary data data_1)
# freq <- data_1 %>% dplyr::count(zip,age,sex)
# freq1 <- group_by(freq) %>% mutate(percent = n/sum(n))
# freq1 <- freq1[,-4]
# freq1$percent <- freq1$percent*n1/(n1+n2)
# #normalize
# freq1$percent <- freq1$percent/sum(freq1$percent,na.rm = TRUE)*n1/(n1+n2)
# pseudo <- merge(x=pseudo,y=freq1,
#                 by=c("zip","age","sex"), all.x=TRUE)
# pseudo <- pseudo[order(pseudo$zip,pseudo$age,pseudo$sex,pseudo$race),]
# colnames(pseudo)[7] <- c("P1") #f(zip,age,sex,S=0)

#P1 use reg/kde to fit (advantage: no NA will occur) (note, kde not working if all X are discrete) 
#f(age,sex|S=0)*f(S=0), then f(zip|age,sex,S=0) (either kernel regress or categorical reg) 
freq <- data_1 %>% dplyr::count(sex,age)
freq1 <- group_by(freq) %>% mutate(percent = n/sum(n))
freq1$percent <- freq1$percent*n1/(n1+n2)
freq1 <- freq1[,-3]
# pseudo2 <- pseudo[,1:6]
pseudo <- merge(x=pseudo,y=freq1, 
                by=c("age","sex"), all.x=TRUE)

# fit <- polr(factor(zip) ~ factor(age)+factor(sex), data = data_1)
# # fit <- polr(factor(zip) ~ age+sex, data = data_1)
# zipp <- names(c(predict(fit, pseudo[1,1:2], type="probs")))
# for (i in 1:length(pseudo$age)){
#   pseudo$P1[i] <- (c(predict(fit, pseudo[i,1:2], type="probs"))[which(zipp == pseudo$zip[i])])*pseudo$percent[i]
# }
# pseudo$P11 <- pseudo$P11/sum(pseudo$P11)*n1/(n1+n2)
# pseudo <-  pseudo[,c(3,1,2,4,5,7)]
# pseudo <- pseudo[order(pseudo$zip,pseudo$sex,pseudo$age,pseudo$race),]

#直接跑 跑不起来太慢了
# H <- Hscv(subset(data_1)[,c(5,6,11,12)],binned=FALSE) 
# P1_kde <- kde(subset(data_1), H, eval.points = pseudo[,c(1,2,6,5)],binned=FALSE)$estimate
pseudo <- pseudo[order(pseudo$age,pseudo$sex,pseudo$zip,pseudo$race),]
freq1 <- freq1[order(freq1$age,freq1$sex),]
pseudo$P1 <- NA
for (j in 1:length(freq1$sex)){
  H <- Hscv(subset(data_1,age==as.numeric(freq1[j,2]) & sex==as.numeric(freq1[j,1]))[,c(12,13)]) 
  pseudo$P1[(length(unique(pseudo$zip))*2*(j-1)+1):(length(unique(pseudo$zip))*2*j)] <- kde(subset(data_1,age==as.numeric(freq1[j,2]) & sex==as.numeric(freq1[j,1]))[,c(12,13)], 
                                                                                                    H, eval.points = pseudo[(length(unique(pseudo$zip))*2*(j-1)+1):(length(unique(pseudo$zip))*2*j),c(6,5)])$estimate*pseudo$percent[(length(unique(pseudo$zip))*2*(j-1)+1):(length(unique(pseudo$zip))*2*j)]
}
# pseudo$P1 <- pseudo$P1/sum(pseudo$P1)*n1/(n1+n2)
pseudo <- pseudo[,-7]

#2.f(X1|X2,S=1) (note, S=1 refers to MAR dataset, strictly speaking we need to fill the data complete by MI, but here we just use the true para)
#also, strictly speaking, we should also use kde to compute density, but we are lazy...
#f(race|zip,age,sex,S=1) via imputed data
#try two imputed race
# freq <- data_22 %>% dplyr::count(zip,age,sex,race_imp1)
# # freq <- data_22 %>% dplyr::count(zip,age,sex,race_imp2)
# freq1 <- group_by(freq,zip,age,sex) %>% mutate(percent = n/sum(n))
# colnames(freq1)[4] <- c("race")
# freq1 <- freq1[,-5]
# 
# pseudo <- merge(x=pseudo,y=freq1,
#                 by=c("zip","age","sex","race"), all.x=TRUE)
# pseudo <- pseudo[order(pseudo$zip,pseudo$age,pseudo$sex,pseudo$race),]
# colnames(pseudo)[8] <- c("P2") #f(race|zip,age,sex,S=1)
#fix NA cases
# pseudo$P2 <- ifelse(is.na(pseudo$P2)==FALSE, pseudo$P2, 10^-50)

#P2 use reg to fit
# pseudo2 <- pseudo[,c(1:6)]
# fit <- polr(factor(race_imp1) ~ factor(zip)+factor(age)+factor(sex), data = data_22)
# racee <- names(c(predict(fit, pseudo[1,c(3,1,2)], type="probs")))
# data_22$age = as.factor(data_22$age)
# data_22$sex = as.factor(data_22$sex)
# data_22$zip = as.factor(data_22$zip)
data_22$race_imp1 <- as.numeric(data_22$race_imp1)
# data_22$race_imp2 <- as.numeric(data_22$race_imp2)

####### Switch race_imp #################
data_22$race_imp <- data_22$race_imp1
# data_22$race_imp <- data_22$race_imp2
#########################################

# fit <- glm(race_imp1 ~zip+age+sex,family=binomial(link='logit'), data=data_22)
# # for (i in 1:length(pseudo2$age)){
# #   pseudo$P2[i] <- (c(predict(fit, pseudo[i,c(3,1,2)], type="probs"))[which(racee == pseudo$race[i])])
# # }
# pseudo$sex <- as.factor(pseudo$sex)
# pseudo$age <- as.factor(pseudo$age)
# pseudo$zip <- as.factor(pseudo$zip)
# pseudo$P2 <- ifelse(pseudo$race==1, 1/(1+exp(-predict(fit, pseudo[,c(3,1,2),drop=FALSE]))), 1-1/(1+exp(-predict(fit, pseudo[,c(3,1,2),drop=FALSE]))))
# fit <- glm(race_imp ~long_s+lat_s+age+sex,family=binomial(link='logit'), data=data_22)
fit <- glm(race_imp ~long_s+lat_s+factor(age)+factor(sex),family=binomial(link='logit'), data=data_22)
pseudo$P2 <- ifelse(pseudo$race==1, 1/(1+exp(-predict(fit, pseudo[,c(5,6,1,2),drop=FALSE]))), 1-1/(1+exp(-predict(fit, pseudo[,c(5,6,1,2),drop=FALSE]))))
pseudo <- pseudo[order(pseudo$zip,pseudo$age,pseudo$sex,pseudo$race),]


#3.f(X1,X2,R=(1,0),S=0)+f(X1,X2,R=(1,1),S=0)+f(X1,X2,R=(0,1),S=0)
#or f(X1,X2,R0=1,S=0)+f(X1,X2,R=(0,1),S=0)
#3.1 compute f(X1,X2,R=(0,1),S=0): use kde 
#f(race,zip,age,sex,R=(0,1),S=0) = f(race,zip,age,sex|R=(0,1),S=0)*f(R=(0,1)|S=0)*f(S=0)
# tem <- subset(data_1, R0==0 & R1==1)
# freq <- tem %>% dplyr::count(zip,age,sex,race2)
# freq1 <- group_by(freq) %>% mutate(percent = n/sum(n))
# freq1 <- freq1[,-5]
# freq1$percent <- freq1$percent*length(tem$case_month)/n1*n1/(n1+n2)
# #normalize
# freq1$percent <- freq1$percent/sum(freq1$percent,na.rm = TRUE)*length(tem$case_month)/n1*n1/(n1+n2)
# colnames(freq1)[4] <- c("race")
# 
# pseudo <- merge(x=pseudo,y=freq1,
#                 by=c("zip","age","sex","race"), all.x=TRUE)
# pseudo <- pseudo[order(pseudo$zip,pseudo$age,pseudo$sex,pseudo$race),]
# colnames(pseudo)[9] <- c("r01") #f(race,zip,age,sex,R=(0,1),S=0)
#NA cases
# pseudo$r01 <- ifelse(is.na(pseudo$r01)==FALSE, pseudo$r01, 10^-50)

#r01 use reg/kde to fit
# f(race,zip,age,sex,R=(0,1),S=0) = f(race,age,sex,R=(0,1),S=0)*f(zip|race,age,sex,R=(0,1),S=0)
# pseudo2 <- pseudo[,c(1:6)]
tem <- subset(data_1, R0==0 & R1==1)
freq <- tem %>% dplyr::count(race2,age,sex)
freq1 <- group_by(freq) %>% mutate(percent = n/sum(n))
freq1$percent <- freq1$percent*length(tem$case_month)/n1*n1/(n1+n2) #part 1: f(race,age,sex,R=(0,1),S=0)
freq1 <- freq1[,-4]
colnames(freq1)[1] <- c("race")
pseudo <- merge(x=pseudo,y=freq1, 
                by=c("race","age","sex"), all.x=TRUE)

pseudo <- pseudo[order(pseudo$age,pseudo$sex,pseudo$race,pseudo$zip),]
freq1 <- freq1[order(freq1$age,freq1$sex,freq1$race),]
pseudo$r01 <- NA
for (j in 1:length(freq1$sex)){
  # if (j != 3){
  H <- Hscv(subset(data_1, R0==0 & R1==1 & age==as.numeric(freq1[j,2]) & sex==as.numeric(freq1[j,3]) & race2==as.numeric(freq1[j,1]))[,c(12,13)]) 
  pseudo$r01[(length(unique(pseudo$zip))*(j-1)+1):(length(unique(pseudo$zip))*j)] <- kde(subset(data_1, R0==0 & R1==1 & age==as.numeric(freq1[j,2]) & sex==as.numeric(freq1[j,3]) & race2==as.numeric(freq1[j,1]))[,c(12,13)], 
                                                                                         H, eval.points = pseudo[(length(unique(pseudo$zip))*(j-1)+1):(length(unique(pseudo$zip))*j),c(6,5)])$estimate*pseudo$percent[(length(unique(pseudo$zip))*(j-1)+1):(length(unique(pseudo$zip))*j)]
  #part 2: f(zip|race,age,sex,R=(0,1),S=0)
  # }
}
# pseudo$r01 <- pseudo$r01/sum(pseudo$r01)*length(tem$case_month)/n1*n1/(n1+n2)
pseudo <- pseudo[,-9]
pseudo <- pseudo[order(pseudo$zip,pseudo$age,pseudo$sex,pseudo$race),]

#3.2 compute f(X1,X2,R0=1,S=0) as whole (rather f(X1,X2,R=(1,0),S=0)+f(X1,X2,R=(1,1),S=0))
#=integral f(X1|Y,X2,R=(1,1),S=0)*f(Y|X2,R0=1,S=0)dY * f(X2,R0=1,S=0)
#=E(f(X1|Y,X2,R=(1,1),S=0) | X2,R0=1,S=0) * f(X2,R0=1,S=0)
#f(X1|Y,X2,R=(1,1),S=0): =kde of f(X1,Y,X2,R=(1,1),S=0)/kde of f(Y,X2,R=(1,1),S=0) (one-step estimator)
#the procedure is: 1.estimate f(Y|X2,R0=1,S=0) and sample some Y (=k) for each subject in R=(0,0)
#                  2.in R=(0,0), compute k kde of f(X1|Y,X2,R=(1,1),S=0) (kde of f(X1,Y,X2,R=(1,1),S=0)/kde of f(Y,X2,R=(1,1),S=0)) based on the sampled Y, along with grid of X1 + X2
#                  3.in R=(0,0), compute empirical average of f(X1|Y,X2,R=(1,1),S=0) based on the sample of Y (=k)

#f(race,zip,age,sex,R0=1,S=0)=[f(race|hosp=0,zip,age,sex,R=(1,1),S=0)*f(hosp=0|zip,age,sex,R0=1,S=0) +
#                              f(race|hosp=1,zip,age,sex,R=(1,1),S=0)*f(hosp=1|zip,age,sex,R0=1,S=0)] *f(zip,age,sex,R0=1,S=0)
# pseudo2 <- pseudo[,c(1:6)]
#f(race|.)也可以用kde跑 即f(race,...)/f(...), 不过跑起来太慢了 就算了
# tem <- subset(data_1, R0==1 & R1==1 & hosp==0)
# freq <- tem %>% dplyr::count(zip,age,sex,hosp,race2)
# freq1 <- group_by(freq,zip,age,sex) %>% mutate(percent = n/sum(n))
# freq1 <- freq1[,-c(4,6)]
# colnames(freq1)[4] <- c("race")
# pseudo <- merge(x=pseudo,y=freq1,
#                 by=c("zip","age","sex","race"), all.x=TRUE)
# # pseudo2 <- pseudo2[order(pseudo2$zip,pseudo2$age,pseudo2$sex,pseudo2$race),]
# colnames(pseudo)[10] <- c("rhosp0") #f(race|hosp=0,zip,age,sex,R=(1,1),S=0)
# # #fix NA cases
# # pseudo$rhosp0 <- ifelse(is.na(pseudo$rhosp0)==FALSE, pseudo$rhosp0, 10^-50)
# tem <- subset(data_1, R0==1 & R1==1 & hosp==1)
# freq <- tem %>% dplyr::count(zip,age,sex,hosp,race2)
# freq1 <- group_by(freq,zip,age,sex) %>% mutate(percent = n/sum(n))
# freq1 <- freq1[,-c(4,6)]
# colnames(freq1)[4] <- c("race")
# pseudo <- merge(x=pseudo,y=freq1,
#                 by=c("zip","age","sex","race"), all.x=TRUE)
# colnames(pseudo)[11] <- c("rhosp1") #f(race|hosp=1,zip,age,sex,R=(1,1),S=0)
#fix NA cases
# pseudo$rhosp1 <- ifelse(is.na(pseudo$rhosp1)==FALSE, pseudo$rhosp1, 10^-50)

#use reg 
# fit <- glm(race2 ~long_s+lat_s+age+sex,family=binomial(link='logit'), data=subset(data_1,hosp==0 & R0==1 & R1==1))
# pseudo2$rhosp00 <- ifelse(pseudo2$race==1, 1/(1+exp(-predict(fit, pseudo2[,c(5,6,2,3),drop=FALSE]))), 1-1/(1+exp(-predict(fit, pseudo2[,c(5,6,2,3),drop=FALSE]))))
# fit <- glm(race2 ~long_s+lat_s+age+sex,family=binomial(link='logit'), data=subset(data_1,hosp==1 & R0==1 & R1==1))
# pseudo2$rhosp11 <- ifelse(pseudo2$race==1, 1/(1+exp(-predict(fit, pseudo2[,c(5,6,2,3),drop=FALSE]))), 1-1/(1+exp(-predict(fit, pseudo2[,c(5,6,2,3),drop=FALSE]))))
fit <- glm(race2 ~long_s+lat_s+factor(age)+factor(sex)+factor(hosp),family=binomial(link='logit'), data=subset(data_1,R0==1 & R1==1))
# fit <- glm(race2 ~long_s+lat_s+age+sex+hosp,family=binomial(link='logit'), data=subset(data_1,R0==1 & R1==1))
pseudo$hosp <- 0
pseudo$rhosp0 <- ifelse(pseudo$race==1, 1/(1+exp(-predict(fit, pseudo[,c(5,6,2,3,10),drop=FALSE]))), 1-1/(1+exp(-predict(fit, pseudo[,c(5,6,2,3,10),drop=FALSE]))))
pseudo <- pseudo[,-c(10)]
pseudo$hosp <- 1
pseudo$rhosp1 <- ifelse(pseudo$race==1, 1/(1+exp(-predict(fit, pseudo[,c(5,6,2,3,11),drop=FALSE]))), 1-1/(1+exp(-predict(fit, pseudo[,c(5,6,2,3,11),drop=FALSE]))))
pseudo <- pseudo[,-c(11)]

# tem <- subset(data_1, R0==1)
# freq <- tem %>% dplyr::count(zip,age,sex,hosp)
# freq1 <- group_by(freq,zip,age,sex) %>% mutate(percent = n/sum(n))
# hosp0 <- subset(freq1,hosp==0)[,-c(4,5)] #f(hosp=0|zip,age,sex,R0=1,S=0)
# hosp1 <- subset(freq1,hosp==1)[,-c(4,5)] #f(hosp=1|zip,age,sex,R0=1,S=0)
# pseudo <- merge(x=pseudo,y=hosp0,
#                 by=c("zip","age","sex"), all.x=TRUE)
# colnames(pseudo)[12] <- c("hosp0")
# #fix NA cases
# # pseudo$hosp0 <- ifelse(is.na(pseudo$hosp0)==FALSE, pseudo$hosp0, 10^-50)
# pseudo <- merge(x=pseudo,y=hosp1,
#                 by=c("zip","age","sex"), all.x=TRUE)
# colnames(pseudo)[13] <- c("hosp1")
#fix NA cases
# pseudo$hosp1 <- ifelse(is.na(pseudo$hosp1)==FALSE, pseudo$hosp1, 10^-50)
fit <- glm(hosp ~long_s+lat_s+factor(age)+factor(sex),family=binomial(link='logit'), data=subset(data_1,R0==1))
# fit <- glm(hosp ~long_s+lat_s+age+sex,family=binomial(link='logit'), data=subset(data_1,R0==1))
pseudo$hosp0 <- 1-1/(1+exp(-predict(fit, pseudo[,c(5,6,2,3),drop=FALSE])))
pseudo$hosp1 <- 1/(1+exp(-predict(fit, pseudo[,c(5,6,2,3),drop=FALSE])))


# tem <- subset(data_1, R0==1)
# freq <- tem %>% dplyr::count(zip,age,sex)
# freq1 <- group_by(freq) %>% mutate(percent = n/sum(n))
# freq1 <- freq1[,-4]
# freq1$percent <- freq1$percent*length(tem$case_month)/n1*n1/(n1+n2)
# #normalize
# freq1$percent <- freq1$percent/sum(freq1$percent,na.rm = TRUE)*length(tem$case_month)/n1*n1/(n1+n2)
# pseudo <- merge(x=pseudo,y=freq1,
#                 by=c("zip","age","sex"), all.x=TRUE)
# colnames(pseudo)[12] <- c("C") #f(zip,age,sex,R0=1,S=0) = f(zip,age,sex|R0=1,S=0)*f(R0=1|S=0)*f(S=0)
#normalize + fix NA cases
# pseudo$C <- ifelse(is.na(pseudo$C)==FALSE, pseudo$C, 10^-50)

#f(zip,age,sex,R0=1,S=0) = f(age,sex|R0=1,S=0)*f(R0=1,S=0) *f(zip|age,sex,R0=1,S=0)
tem <- subset(data_1, R0==1)
freq <- tem %>% dplyr::count(sex,age)
freq1 <- group_by(freq) %>% mutate(percent = n/sum(n))
freq1$percent <- freq1$percent*length(tem$case_month)/n1*n1/(n1+n2)
freq1 <- freq1[,-3]
pseudo <- merge(x=pseudo,y=freq1, 
                by=c("age","sex"), all.x=TRUE)

pseudo <- pseudo[order(pseudo$age,pseudo$sex,pseudo$zip,pseudo$race),]
freq1 <- freq1[order(freq1$age,freq1$sex),]
pseudo$CC <- NA
for (j in 1:length(freq1$sex)){
  H <- Hscv(subset(data_1, R0==1 & age==as.numeric(freq1[j,2]) & sex==as.numeric(freq1[j,1]))[,c(12,13)]) 
  pseudo$CC[(length(unique(pseudo$zip))*2*(j-1)+1):(length(unique(pseudo$zip))*2*j)] <- kde(subset(data_1, R0==1 & age==as.numeric(freq1[j,2]) & sex==as.numeric(freq1[j,1]))[,c(12,13)], 
                                                                                            H, eval.points = pseudo[(length(unique(pseudo$zip))*2*(j-1)+1):(length(unique(pseudo$zip))*2*j),c(6,5)])$estimate*pseudo$percent[(length(unique(pseudo$zip))*2*(j-1)+1):(length(unique(pseudo$zip))*2*j)]
}
# pseudo$CC <- pseudo$CC/sum(pseudo$CC)*length(tem$case_month)/n1*n1/(n1+n2)
pseudo <- pseudo[,-14]

#wrap up for f(race,zip,age,sex,R0=1,S=0)=[f(race|hosp=0,zip,age,sex,R=(1,1),S=0)*f(hosp=0|zip,age,sex,R0=1,S=0) +
#                                          f(race|hosp=1,zip,age,sex,R=(1,1),S=0)*f(hosp=1|zip,age,sex,R0=1,S=0)]*f(zip,age,sex,R0=1,S=0)
pseudo$r1 <- (pseudo$rhosp0*pseudo$hosp0+pseudo$rhosp1*pseudo$hosp1)*pseudo$CC
# sum(pseudo$r1, na.rm = TRUE) 
# pseudo$r1 <- pseudo$r1/sum(pseudo$r1)*length(tem$case_month)/n1*n1/(n1+n2)
# tem <- subset(data_1, R0==1)
# freq <- tem %>% dplyr::count(zip,age,sex,race2)
# freq1 <- group_by(freq) %>% mutate(percent = n/sum(n))
# freq1$percent <- freq1$percent*length(tem$case_month)/n1*n1/(n1+n2)
# freq1 <- freq1[,-5]
# colnames(freq1)[4] <- c("race")
# pseudo <- merge(x=pseudo,y=freq1,
#                 by=c("zip","age","sex","race"), all.x=TRUE)
# colnames(pseudo)[14] <- c("r1_t")


#finalize imputation dist for race: #f(zip,race,age,sex,R0=0,R1=0,S=0): =f(zip,age,sex,S=0)*f(race|zip,age,sex,S=1) 
#                                                                        - [f(zip,age,sex,race,R0=1,S=0)+f(zip,age,sex,race,R=(0,1),S=0)]
pseudo$r00 <- pseudo$P1*pseudo$P2 - (pseudo$r1+pseudo$r01)
# sum(pseudo$r00, na.rm = TRUE)
#for some negative density, we simply assign it to 0
pseudo$r00_n <- ifelse(pseudo$r00<0, 0, pseudo$r00)

# #normalize?
# pseudo2 <- pseudo
# pseudo$P1 <- pseudo$P1/sum(pseudo$P1)*n1/(n1+n2)
# pseudo$r1 <- pseudo$r1/sum(pseudo$r1)*length(tem$case_month)/n1*n1/(n1+n2)
# pseudo$r01 <- pseudo$r01/sum(pseudo$r01)*length(tem$case_month)/n1*n1/(n1+n2)
# pseudo$r00_s <- pseudo$P1*pseudo$P2 - (pseudo$r1+pseudo$r01)
# pseudo$r00_n_s <- ifelse(pseudo$r00_s<0, 0, pseudo$r00_s)


#impute race
data_1 <- data_1[order(data_1$zip,data_1$age,data_1$sex,data_1$race2),]
combi <- rep(NA)
for (i in 1:length(pseudo$zip)){
  combi[i] <- paste(pseudo[i,4],pseudo[i,1],pseudo[i,2],sep = "") #zip+age+sex
}

# data_1 <- data_1_true
#impute all race in one data by row (slow but more accurate)
data_1$race_imp <- NA
data_1$race_imp <- ifelse(is.na(data_1$race2)==TRUE, NA, data_1$race2)
data_1$flag <- NA
for (i in 1:length(data_1$case_month)){
  #imputation for race in R=(1,0)
  if (data_1$R0[i]==1 & data_1$R1[i]==0) {
    #impute method 1: based on f(race|zip,age,sex,hosp, R=(1,0)) or f(race|zip,age,sex,hosp, R=(1,1)) by assump c,
    #f(race|hosp,zip,age,sex,R=(1,0))=f(race|hosp,zip,age,sex,R=(1,1)), separated by hosp=0,1
    if (data_1$hosp[i] ==0)  data_1$race_imp[i] <-  sample(unique(pseudo$race), 1, replace=TRUE,
                                                           pseudo$rhosp0[c(which(combi == paste(data_1[i,4],data_1[i,5],data_1[i,6],sep = "")))])
    if (data_1$hosp[i] ==1)  data_1$race_imp[i] <-  sample(unique(pseudo$race), 1, replace=TRUE,
                                                           pseudo$rhosp1[c(which(combi == paste(data_1[i,4],data_1[i,5],data_1[i,6],sep = "")))])
  }else if (data_1$R0[i]==0 & data_1$R1[i]==0){
    #imputation for race in R=(0,0) (based on above long derivation for LHS)
    if (pseudo$r00_n[c(which(combi == paste(data_1[i,4],data_1[i,5],data_1[i,6],sep = "")))][1]==0 & pseudo$r00_n[c(which(combi == paste(data_1[i,4],data_1[i,5],data_1[i,6],sep = "")))][2]==0) {
      data_1$race_imp[i] <- sample(unique(pseudo$race), 1, replace=TRUE, c(0.5, 0.5))
      data_1$flag[i] <- 1
    }else{
    data_1$race_imp[i] <- sample(unique(pseudo$race), 1, replace=TRUE,
                                 pseudo$r00_n[c(which(combi == paste(data_1[i,4],data_1[i,5],data_1[i,6],sep = "")))])
    data_1$flag[i] <- 0
    }
  }
}
# table(data_1$flag)
# tem <- subset(data_1, flag==1)
# tem %>% dplyr::count(flag,R0,R1, zip,age,sex)
# tem <- subset(data_1,zip=="47" & age==2 & sex==1)
# tem %>% dplyr::count(R0,R1, zip,age,sex,)
data_1 <- data_1[,-15]

data_1 %>% dplyr::count(race2, race_imp)

# #another method, faster, but causes more inaccuracy, not used.
# #impute race in R=(1,0)
# tem10 <- subset(data_1, R0==1 & R1==0, select=c(zip,long_s,lat_s,age,sex,hosp,R0,R1))
# tem10_simp <- unique(tem10)
# tem10_simp$race_imp <- NA
# for (i in 1:length(tem10_simp$zip)){
#   #impute method 1: based on f(race|zip,age,sex,hosp, R=(1,0)) or f(race|zip,age,sex,hosp, R=(1,1)) by assump c, 
#   #f(race|hosp,zip,age,sex,R=(1,0))=f(race|hosp,zip,age,sex,R=(1,1)), separated by hosp=0,1
#   if (tem10_simp$hosp[i] ==0)  tem10_simp$race_imp[i] <-  sample(unique(pseudo$race), 1, replace=TRUE, 
#                                                                  pseudo$rhosp0[c(which(combi == paste(tem10_simp[i,1],tem10_simp[i,4],tem10_simp[i,5],sep = "")))])
#   if (tem10_simp$hosp[i] ==1)  tem10_simp$race_imp[i] <-  sample(unique(pseudo$race), 1, replace=TRUE, 
#                                                                  pseudo$rhosp1[c(which(combi == paste(tem10_simp[i,1],tem10_simp[i,4],tem10_simp[i,5],sep = "")))])
# }
# #impute race in R=(0,0)
# tem00 <- subset(data_1, R0==0 & R1==0, select=c(zip,long_s,lat_s,age,sex,hosp,R0,R1))
# tem00_simp <- unique(tem00)
# tem00_simp$race_imp <- NA
# tem00_simp$flag <- NA
# for (i in 1:length(tem00_simp$zip)){
#   #imputation for race in R=(0,0) (based on above long derivation for LHS)
#   if (pseudo$r00_n[c(which(combi == paste(tem00_simp[i,1],tem00_simp[i,4],tem00_simp[i,5],sep = "")))][1]==0 & pseudo$r00_n[c(which(combi == paste(tem00_simp[i,1],tem00_simp[i,4],tem00_simp[i,5],sep = "")))][2]==0) {
#     tem00_simp$race_imp[i] <- sample(unique(pseudo$race), 1, replace=TRUE, c(0.5, 0.5))
#     tem00_simp$flag[i] <- 1
#   }else{
#     tem00_simp$race_imp[i] <- sample(unique(pseudo$race), 1, replace=TRUE, 
#                                      pseudo$r00_n[c(which(combi == paste(tem00_simp[i,1],tem00_simp[i,4],tem00_simp[i,5],sep = "")))])
#     tem00_simp$flag[i] <- 0
#   }
# }
# table(tem00_simp$flag)
# tem00_simp <- tem00_simp[,-10]
# 
# tem <- rbind(tem10_simp,tem00_simp)
# data_1 <- merge(x=data_1,y=tem, 
#                 by=c("zip","long_s","lat_s","age","sex","hosp","R0","R1"), all.x=TRUE)
# data_1 <- data_1[,c(9:11,1,4:5,12,6,13,8:7,3:2,14)]
# data_1 <- data_1[order(data_1$zip,data_1$age,data_1$sex,data_1$race2),]
# data_1$race_imp <- ifelse(is.na(data_1$race2)==TRUE, data_1$race_imp, data_1$race2)
# 
# remove(tem)
# remove(tem00)
# remove(tem00_simp)
# remove(tem10)
# remove(tem10_simp)
# 
# data_1_tem <- data_1
# data_1_tem %>% dplyr::count(race2, race_imp)
# tem <- subset(data_1_tem, R0==1 & R1==0)
# tem %>% dplyr::count(zip,age,sex,race2, race_imp)
# tem <- subset(data_1, R0==1 & R1==0)
# tem %>% dplyr::count(zip,age,sex,race2, race_imp)
# tem <- subset(data_1_tem, R0==1 & R1==0 & zip=="09" & age==1 & sex==1)
# tem %>% dplyr::count(zip,age,sex,hosp,race2, race_imp)
# tem <- subset(data_1, R0==1 & R1==0 & zip=="09" & age==1 & sex==1)
# tem %>% dplyr::count(zip,age,sex,hosp,race2, race_imp)

# data_1 %>% dplyr::count(R0,R1,race2, race_imp)
# data_11 <- data_1
# data_1 <- data_11

##############################################################################################################
#####################################  Extension  #########################################################
#now we conduct the estimation as if there are only R0 (=0,1) while no R1 exists, since missing X1 are all imputed already.
#Note, we might not implement extension 1 (joint inference), consider N of CC in MNAR data is large enough.
#here technically we have to impute missing X1 in MAR data, but we cheat and just use the true X1...
# densratio_obj <- densratio(subset(test_11,R0==1)[,4:5], subset(test_0,R0==1)[,4:5])
# w_hat <- densratio_obj$compute_density_ratio(subset(test_0,R0==1)[,4:5]) #weight for CC in MAR data, test_0
# test_11$w <- 1
# test_0_w <- subset(test_0,R0==1, select=c("cluster","X1","X2"))
# test_0_w$w <- w_hat
# # test_0_w$w_n <- w_hat/sum(w_hat)*(length(test_0_w$X1)) #normalize w s.t. the sum of w =N for MAR CC
# pool <- rbind(subset(test_11, R0==1, select=c("cluster","X1","X2","w")),test_0_w)
# 
# #1.1 compute H using MNAR CC only -scale up later
# bw1 <- Hscv(subset(pool,cluster==1)[,c(2,3)])
# #1.2 compute H using pooled but replicated data -scale down later
# #note, bw2 and bw1 are similar, so we only apply bw1 from now on.
# round <- 1
# pool2 <- pool
# pool2$w <- round(pool2$w, round)
# #note, this step is to remove those useless points from MAR, mostly likely since they are beyond the domain as in MNAR
# #and the increased N in pooled CC is not really the N of MAR CC (unless two CC have a lot of overlapped data)
# pool2 <- subset(pool2,w>0)
# 
# #compare final kde estimate
# #scaled bw
# n0 <- length(subset(pool,cluster==1)$X1) #N for MNAR CC
# n1 <- length(subset(pool2)$X1) #N for pooled CC 
# # n2 <- sum(pool2$w)*(10^(round)) #N for replicated pooled CC
# d <- 2
# bw1_s <- bw1*(n1/n0)^(-2/(d+4)) #scaled down (since n0 < n1 and large N -> small H)
# 
# #compute kde1 of f(X1,X2, R0==1)
# kde1 <- kde(pool2[,c(2,3)], bw1_s, w=pool2$w, eval.points = test_11[,c(4,5)])$estimate  #using H1 and pooled CC

#if not use joint inference 
#note, for one specific DAG, imputation model for Y becomes: 
# f(hosp|zip,age,sex,race,R0=0) =f(hosp|zip,age,sex,race,R0=1)*cosine(zip,age,sex,race,hosp), or
# f(hosp|zip,age,sex,race,R0=0) =f(hosp|zip,age,sex,race,R0=1)*cosine(zip,race,hosp)
#so the est for cosine will be simplified, as for all below steps.
#f(zip,race,R0=1,S=0) via direct kde but slow, or f(race,R0=1,S=0)*f(zip|race,R0=1,S=0) like above with two parts
#even, if we use original zip, no kde is needed just empirical proportion (but might have extrapolation issue since zip in R0=1 is not full)
#direct kde: slow, another issue is we treat race as numerical here
# H0 <- Hscv(subset(data_1, R0==1)[,c(12:14)])
# kde1 <- kde(subset(data_1, R0==1)[,c(12:14)], H0, eval.points = data_1[,c(12:14)])$estimate
# data_1[,15] <-  kde1*
#                (length(subset(data_1, R0==1)$case_month)/n1)*(n1/(n1+n2))
# remove(kde1) 
# colnames(data_1)[15]<- c("kde11")
# remove(H0)
#kde1 = f(zip,race,R0=1,S=0) =f(race,R0=1,S=0)*f(zip|race,R0=1,S=0)
# tem <- subset(data_1, R0==1)
# freq <- tem %>% dplyr::count(race_imp,long_s,lat_s)
# freq <- freq[,-c(4)]
# freq_full <- data_1 %>% dplyr::count(race_imp,long_s,lat_s)
# freq_full <- freq_full[,-4]
# freq <- merge(x=freq_full,y=freq, 
#                 by=c("race_imp","long_s","lat_s"), all.x=TRUE)
# 
# H0 <- Hscv(subset(data_1, R0==1 & race_imp==0)[,c(13,12)])  #f(zip|race,R0=1,S=0)
# H1 <- Hscv(subset(data_1, R0==1 & race_imp==1)[,c(13,12)]) 
# freq$kde1 <- ifelse(freq$race_imp==0, 
#                     kde(subset(data_1, R0==1 & race_imp==0)[,c(13,12)], H0, eval.points = freq[,c(2,3)])$estimate*(1-mean(tem$race_imp))* 
#                     length(tem$case_month)/n1*n1/(n1+n2), 
#                     kde(subset(data_1, R0==1 & race_imp==1)[,c(13,12)], H1, eval.points = freq[,c(2,3)])$estimate*(mean(tem$race_imp))* 
#                     length(tem$case_month)/n1*n1/(n1+n2))
# # freq$kde1 <- freq$kde1/sum(freq$kde1)*   (length(subset(data_1, R0==1)$case_month)/n1)*(n1/(n1+n2))
# remove(H0)
# remove(H1)
# data_1 <- merge(x=data_1,y=freq, 
#                 by=c("race_imp","lat_s","long_s"), all.x=TRUE)
# data_1 <- data_1[,c(4:14,2,3,1,15)]
# data_1 <- data_1[order(data_1$zip,data_1$age,data_1$sex,data_1$race),]


#estimation of cosine
#if not using extension 1:
#different from strategy 1, here under the integral we use f(X1,X2,R0=1), since the missing X1 in R=(1,0) has been imputed now,
#so it is really f(X1,X2,R0=1) or f(X1,X2,R=(1,1))+f(X1,X2,R=(1,0) that we need.
# bw1 <- Hscv(subset(data_1, R0==1)[,c(4,5)])
# kde1 <- kde(subset(data_1, R0==1)[,c(4,5)], bw1, eval.points = data_1[,c(4,5)])$estimate
# data_1[,12] <-  kde1*
#   (length(subset(data_1, R0==1)$ID)/length(data_1$ID)) *
#   (length(data_1$ID)/n)
# remove(kde1)
# # remove(H)
#standardize hosp and X0 (reduced to only zip)
# M_mu <- colMeans(subset(data_1, R0==1)[,c(8,12,13)]) #hosp, lat_s, long_s
# M_cov <- cov(subset(data_1, R0==1)[,c(8,12,13)])
# fit_M <- subset(data_1, R0 == 1)
# M_mu  <- colMeans(fit_M[, c("hosp","lat_s","long_s")], na.rm = TRUE)
# M_cov <- cov(fit_M[, c("hosp","lat_s","long_s")], use = "complete.obs")
# A_inv <- solve(expm::sqrtm(M_cov))
# 
# freq <- subset(data_1 %>% dplyr::count(hosp,lat_s,long_s), is.na(hosp)==FALSE)
# freq <- freq[,-4]
# for (i in 1:length(freq$hosp)){
#   freq[i,c(4,5,6)] <- as.numeric(solve(expm::sqrtm(M_cov))%*%t(freq[i,c(1,2,3)]-M_mu))
# }
# data_1 <- merge(x=data_1,y=freq,
#                 by=c("hosp","lat_s","long_s"), all.x=TRUE)
# data_1 <- data_1[,c(4:10,1,11:13,2,3,14,15:18)]
# data_1 <- data_1[order(data_1$zip,data_1$age,data_1$sex,data_1$race),]
# colnames(data_1)[16:18] <- c("hosp_s","lat_ss","long_ss")


#construct h_j(M)
#h_j(M) = e^(-M*M)*M^lamda_j
#I think using all even power term is not reasonable, since then we would like cases that:
#e.g., in two cases where Y has same absolute value but opposite sign, using all even power would result in same h_j, hence eventually same predicted cosine or P(R|.),
#however, in true P(R|.) model, these two would have different P(R|.) considering it is linear in Y.
#specify lambda_j
# lambda <- matrix(data=c(1,1,1,
#                         2,2,2,
#                         3,3,3,
#                         4,4,4,
#                         5,5,5),nrow=J, ncol=3, byrow=TRUE)
# 
# data_1 <- data_1[,1:18]
# freq <- subset(data_1 %>% dplyr::count(hosp_s,lat_ss,long_ss), is.na(hosp_s)==FALSE)
# freq <- freq[,-4]
# for (i in 1:length(freq$hosp_s)){
#   expm <- exp(-sum(apply(freq[i,1:3], 2, FUN = function(x) (x^2))))
#   for (j in 1:J){
#     freq[i,(3+j)] <- expm*(freq[i,1]^lambda[j,1])*(freq[i,2]^lambda[j,2])*(freq[i,3]^lambda[j,3])
#   }
# }
# data_1 <- merge(x=data_1,y=freq, 
#                 by=c("hosp_s","lat_ss","long_ss"), all.x=TRUE)
# data_1 <- data_1[,c(4:18,1:3,19:23)]
# data_1 <- data_1[order(data_1$zip,data_1$age,data_1$sex,data_1$race),]
# 
# colnames(data_1)[19:(19+J-1)] <- c("h1","h2","h3","h4","h5")
# rho <- exp(-1 * (data_1$hosp_s^2 + data_1$lat_ss^2 + data_1$long_ss^2))
# 
# Hmat <- matrix(NA, nrow(data_1), J)
# for (j in 1:J) {
#   Hmat[, j] <- rho *
#     (data_1$hosp_s^lambda[j,1]) *
#     (data_1$lat_ss^lambda[j,2]) *
#     (data_1$long_ss^lambda[j,3])
# }
# colnames(Hmat) <- paste0("h", 1:J)
# data_1[, paste0("h", 1:J)] <- Hmat


#compute expectation of E(h_j(M)|X1,X2,R0=1,S=0)
#or E(h_j(M)|zip,race,R0=1,S=0)
#1.one way is to fit a linear reg
#note, however, even the predictor could be parameterized as non-parametric splines, we sill need to impose distributional assumption on h_j
#parametrically, we could compute this using a simple linear reg (if X & Z are discrete, we could calculate empirical mean in each subgroup)
# coef <- matrix(data=NA,nrow=J,ncol=4)
# coef[1,]<- lm(h1~X1+X2+Z, data=subset(test_1, cluster==1 & R0==1))$coefficients
# coef[2,]<- lm(h2~X1+X2+Z, data=subset(test_1, cluster==1 & R0==1))$coefficients
# coef[3,]<- lm(h3~X1+X2+Z, data=subset(test_1, cluster==1 & R0==1))$coefficients
# ...

#non-parametrically, we could use smoothing spline (s) to fit a reg and estimate the mean of h_j
#2.1.generalized additive model (gam) (X1,X2,Z each needs a basis non-linear smooth function and all together are added to approximate h)
#note, for gam, if we want any X to be linear, just drop the s(.) (https://r.qcbs.ca/workshop08/book-en/gam-with-multiple-smooth-terms.html)
#one limitation is that by using gam, no interaction effect are considered.
# mod_ss <- gam(h1 ~ s(X1)+s(X2)+s(Z), data = subset(test_1, R0==1), method = "REML") #normal dist, qq plot shows poor fit
# summary(mod_ss) 
# AIC(mod_ss)
# mod_ss1 <- gam(h1 ~ s(X2)+s(Y), data = subset(test_1, R0==1), method = "REML", family=scat)  #t dist, since heavy tail
# #note, choosing different dist for residuals might NOT matter that much here, as we are only interested in conditional mean (rather apply MLE for est of coef)
# # predict.gam(mod_ss1, test_1[3,c(5,6,8)])
# # fitted(mod_ss1)[3]
# mod_ss2 <- gam(h2 ~ s(X1)+s(X2)+s(Z), data = subset(test_1, R0==1), method = "REML", family=scat)  
# mod_ss3 <- gam(h3 ~ s(X1)+s(X2)+s(Z), data = subset(test_1, R0==1), method = "REML", family=scat) 
# mod_ss4 <- gam(h4 ~ s(X1)+s(X2)+s(Z), data = subset(test_1, R0==1), method = "REML", family=scat) 
# mod_ss5 <- gam(h5 ~ s(X1)+s(X2)+s(Z), data = subset(test_1, R0==1), method = "REML", family=scat) 
# ...

# summary(mod_ss1)   #high edf values imply the corresponding predictor tends to be non-linear
# AIC(mod_ss)
# hist(mod_ss$residuals)
# plot(mod_ss$fitted.values, subset(test_1, R0==1)$h1)
# qqPlot(mod_ss$residuals)
# par(mfrow=c(1,3))
# plot(mod_ss)

#compute H_j, using above method 2 of smoothing spline regression
# E(h_j(M)|zip,race,R0=1,S=0)
# hist(data_1$h1)
# hist(data_1$h2)
# hist(data_1$h3)
# hist(data_1$h4)
# hist(data_1$h5)
#gam cannot be used, since race2 only has 2 levels; if use original 4-level race, might work...
# mod_ss1 <- gam(h1 ~ s(long_s,lat_s,race_imp), data = subset(data_1, R0==1), method = "REML", family=scat, min.df=3) 
# mod_ss2 <- gam(h2 ~ s(long_s,lat_s,race_imp), data = subset(data_1, R0==1), method = "REML", family=scat, min.df=3) 
# mod_ss3 <- gam(h3 ~ s(long_s,lat_s,race_imp), data = subset(data_1, R0==1), method = "REML", family=scat, min.df=3) 
# mod_ss4 <- gam(h4 ~ s(long_s,lat_s,race_imp), data = subset(data_1, R0==1), method = "REML", family=scat, min.df=3) 
# mod_ss5 <- gam(h5 ~ s(long_s,lat_s,race_imp), data = subset(data_1, R0==1), method = "REML", family=scat, min.df=3) 
#so we switch to parametric glm to estimate the mean
# mod_ss1 <- glm(h1 ~ long_s+lat_s+factor(race_imp), data = subset(data_1, R0==1))
# mod_ss2 <- glm(h2 ~ long_s+lat_s+factor(race_imp), data = subset(data_1, R0==1))
# mod_ss3 <- glm(h3 ~ long_s+lat_s+factor(race_imp), data = subset(data_1, R0==1))
# mod_ss4 <- glm(h4 ~ long_s+lat_s+factor(race_imp), data = subset(data_1, R0==1))
# mod_ss5 <- glm(h5 ~ long_s+lat_s+factor(race_imp), data = subset(data_1, R0==1))
# # mod_ss1 <- glm(h1 ~ long_s+lat_s+race_imp, data = subset(data_1, R0==1))
# # mod_ss2 <- glm(h2 ~ long_s+lat_s+race_imp, data = subset(data_1, R0==1))
# # mod_ss3 <- glm(h3 ~ long_s+lat_s+race_imp, data = subset(data_1, R0==1))
# # mod_ss4 <- glm(h4 ~ long_s+lat_s+race_imp, data = subset(data_1, R0==1))
# # mod_ss5 <- glm(h5 ~ long_s+lat_s+race_imp, data = subset(data_1, R0==1))
#  
# data_1[,24] <- predict(mod_ss1, data_1[,c(13,12,14)])
# data_1[,25] <- predict(mod_ss2, data_1[,c(13,12,14)])
# data_1[,26] <- predict(mod_ss3, data_1[,c(13,12,14)])
# data_1[,27] <- predict(mod_ss4, data_1[,c(13,12,14)])
# data_1[,28] <- predict(mod_ss5, data_1[,c(13,12,14)])
# colnames(data_1)[24:(24+J-1)] <- c("H1","H2","H3","H4","H5")
# 
# remove(mod_ss1)
# remove(mod_ss2)
# remove(mod_ss3)
# remove(mod_ss4)
# remove(mod_ss5)
# H_hat <- matrix(NA, nrow(data_1), J)
# data_fit <- subset(data_1, R0 == 1)
# 
# for (j in 1:J) {
#   hname <- paste0("h", j)
#   form  <- as.formula(
#     paste0(hname, " ~ long_s + lat_s + factor(race_imp)")
#   )
#   mod_j <- lm(form, data = data_fit)
#   H_hat[, j] <- predict(mod_j, newdata = data_1)
#   rm(mod_j)
# }
# 
# colnames(H_hat) <- paste0("H", 1:J)
# data_1[, paste0("H", 1:J)] <- H_hat


#estimate LHS：f(X1,X2|R0=0,S=0) (since now we only have two subgroups, R=(0,1) and R=(1,1), the imputation of Y is only within R=(0,1)).
#new LHS = f(X1,X2|R0=0,S=0)*f(R0=0|S=0)*f(S=0)
#or      = f(zip,race|R0=0,S=0)*f(R0=0|S=0)*f(S=0) =f(zip|race,R0=0,S=0)*f(race|R0=0,S=0)*f(R0=0|S=0)*f(S=0)
# tem <- subset(data_1, R0==0)
# freq <- tem %>% dplyr::count(race_imp,long_s,lat_s)
# freq <- freq[,-c(4)]
# freq_full <- data_1 %>% dplyr::count(race_imp,long_s,lat_s)
# freq_full <- freq_full[,-4]
# freq <- merge(x=freq_full,y=freq, 
#               by=c("race_imp","long_s","lat_s"), all.x=TRUE)
# 
# H0 <- Hscv(subset(tem, race_imp==0)[,c(13,12)]) 
# H1 <- Hscv(subset(tem, race_imp==1)[,c(13,12)]) 
# freq$kde0 <- ifelse(freq$race_imp==0, 
#                     kde(subset(tem, race_imp==0)[,c(13,12)], H0, eval.points = freq[,c(2,3)])$estimate*(1-mean(tem$race_imp))* 
#                     length(tem$case_month)/n1*n1/(n1+n2), 
#                     kde(subset(tem, race_imp==1)[,c(13,12)], H1, eval.points = freq[,c(2,3)])$estimate*(mean(tem$race_imp))* 
#                     length(tem$case_month)/n1*n1/(n1+n2))
# # freq$kde0 <- freq$kde0/sum(freq$kde0)*length(subset(data_1, R0==0)$case_month)/n1*n1/(n1+n2)
# remove(H0)
# remove(H1)
# data_1 <- merge(x=data_1,y=freq, 
#                 by=c("race_imp","long_s","lat_s"), all.x=TRUE)
# data_1 <- data_1[,c(4:14,3,2,1,15:29)]
# data_1 <- data_1[order(data_1$zip,data_1$age,data_1$sex,data_1$race),]


#compute T: H*kde1
# data_1[,30:(30+J-1)] <- data_1[,24:(24+J-1)]*(data_1$kde1) 
# colnames(data_1)[30:(30+J-1)] <- c("T1","T2","T3","T4","T5")


#solve for beta
# #compute constraint
# r <- 10
# # order <- matrix(data=c(0,0,
# #                        0,1,
# #                        0,2,
# #                        1,0,
# #                        1,1,
# #                        2,0), nrow=6,byrow=TRUE)
# order <- matrix(data=c(0,0,0,
#                        0,1,0,
#                        0,0,1,
#                        1,0,0,
#                        0,2,0,
#                        0,0,2,
#                        2,0,0,
#                        1,1,0,
#                        1,0,1,
#                        0,1,1), nrow=10,byrow=TRUE)
# #compute M
# covv <- solve(expm::sqrtm(M_cov))
# 
# # covv <- solve(expm::sqrtm(cov(test_1[,c(6,5)])))
# # M_mu <- colMeans(test_1[,c(6,5)])
# # covv <- round(solve(expm::sqrtm(M_cov)),1)
# # M_mu <- round(M_mu,1)
# #m[1]: (covv[1,1]*(Y-M_mu[1])+covv[1,2]*(X2-M_mu[2]))
# #m[2]: (covv[2,1]*(Y-M_mu[1])+covv[2,2]*(X2-M_mu[2]))
# #M^t*M = m[1]^2+m[2]^^2
# 
# #Newey's method
# #compute H'H (J by J matrix)
# H <- list()
# for (i in 1:r){
#   H[[i]] <- matrix(data=NA,nrow=J,ncol=J)
#   for (p in 1:J){
#     for (q in 1:J){
#       H[[i]][p,q] <- derivative(f=paste0("exp(-(2*(",covv[1,1],"*(y-",M_mu[1],")+",covv[1,2],"*(x2-",M_mu[2],"))^2+2*(",covv[2,1],"*(y-",M_mu[1],")+",covv[2,2],"*(x2-",M_mu[2],"))^2))*((",covv[1,1],"*(y-",M_mu[1],")+",covv[1,2],"*(x2-",M_mu[2],"))^(",lambda[p,1],"+",lambda[q,1],"))*((",covv[2,1],"*(y-",M_mu[1],")+",covv[2,2],"*(x2-",M_mu[2],"))^(",lambda[p,2],"+",lambda[q,2],"))"),
#                                 var = c("y","x2"), order = c(order[i,]))  #dh_p*h_q/dydx2
#     }
#   }
# }
# 
# DD <- list()
# D <- matrix(data=NA,nrow=J,ncol=J)
# for (i in 1:r){
#   #since integration w.r.t to discrete X2 is just a sum, we only integrate Y given fixed X2, then do the sum for X2
#   for (p in 1:J){
#     for (q in 1:J){
#       x2 <- 0
#       f0 <- function(y) eval(parse(text =H[[i]][p,q],keep = FALSE))*
#         (1+(covv[1,1]*(y-M_mu[1])+covv[1,2]*(0-M_mu[2]))^2 + (covv[2,1]*(y-M_mu[1])+covv[2,2]*(0-M_mu[2]))^2)^delta0
#       D1 <- adaptIntegrate(f0, lowerLimit = min(test_1$Y),upperLimit = max(test_1$Y))$integral
#       
#       x2 <- 1
#       f1 <- function(y) eval(parse(text =H[[i]][p,q],keep = FALSE))*
#         (1+(covv[1,1]*(y-M_mu[1])+covv[1,2]*(1-M_mu[2]))^2 + (covv[2,1]*(y-M_mu[1])+covv[2,2]*(1-M_mu[2]))^2)^delta0
#       D2 <- adaptIntegrate(f1, lowerLimit = min(test_1$Y),upperLimit = max(test_1$Y))$integral
#       
#       D[p,q] <- D1 + D2
#     }
#   }
#   DD[[i]] <- D
# }
# lamtha <- DD[[1]]+DD[[2]]+DD[[3]]+ DD[[4]]+  DD[[5]] +DD[[6]] 
# 
# #quadratic programming
# #solve beta via a quadratic programming problem
# #here it is fitting f(X1,X2,R0=0) or f(X1,X2,R=(0,1))+f(X1,X2,R=(0,0)) = sum of beta*T
# test_ls <- subset(data_1,select=c(kde0,T1,T2,T3,T4,T5),R0==0)
# # test_ls <- subset(data_1,select=c(ID,kde0,T1,T2,T3,T4,T5),R0==0 & R1==0)
# 
# qc <- quadcon(Q=lamtha, dir="<=", val=B, id=colnames(test_ls[,3:7]), use=TRUE)
# #least sum of square: Y'Y - 2X'YBeta + Beta'X'XBeta (function for Beta, Beta is 5 by 1 vector)
# f <- quadfun(Q=t(as.matrix(test_ls[,3:7]))%*%as.matrix(test_ls[,3:7]),    #Beta'X'XBeta
#              a=-2*t(as.matrix(test_ls[,3:7]))%*%as.matrix(test_ls[,2]),   #-2Beta'X'Y
#              d=t(as.matrix(test_ls[,2]))%*%as.matrix(test_ls[,2]),        #Y'Y
#              id=colnames(test_ls[,3:7]))
# #for unconstrained reg
# # mycop <- cop(f = f)
# # res <- solvecop(mycop)
# # validate(mycop, res)
# # t(c(res$x))%*%lamtha%*%c(res$x) 
# # ls #matched
# #for constrained reg
# mycop <- cop(f = f,
#              qc = qc)
# res <- solvecop(mycop)
#unconstrained estimation (should be equivalent to above unconstrained reg)
# ls <- lm(kde0~T1+T2+T3+T4+T5-1, data=subset(data_1, R0==0))
# beta_hat <- ls$coefficients
# cor(subset(data_1, R0==0)[,30:34])
# rankifremoved <- sapply(1:ncol(subset(data_1, R0==0)[,c(30,31,32,33)]), function (x) qr(subset(data_1, R0==0)[,c(30,31,32,33)][,-x])$rank)
# which(rankifremoved == max(rankifremoved))

#########################################################################################################
#compute cosine = sum of beta*h
# for (i in 1:length(compare$ID)){
#   #without constraint
#   compare$cos_fit[i] <- sum(data_1[i,16:(16+J-1)]*ls$coefficients) #cosine: P(R=0|.)/P(R=1|.)
#   #with constraint
#   # compare$cos_fit_c[i] <- sum(data_1[i,16:(16+J-1)]*res$x) #cosine: P(R=0|.)/P(R=1|.)
# }
# freq <- data_1 %>% dplyr::count(R0,h1,h2,h3,h4,h5)
# freq <- freq[,-7]
# for (i in 1:length(freq$h1)){
#   #without constraint
#   freq$cos_fit[i] <- sum(freq[i,2:6]*ls$coefficients,na.rm = TRUE)
#   #with constraint
#   # freq$cos_fit_c[i] <- sum(freq[i,1:5]*res$x,na.rm = TRUE)
# }
# freq$cos_fit <- ifelse(freq$R0==0, NA, freq$cos_fit)
# freq <- freq[,-1]
# data_1 <- merge(x=data_1,y=freq, 
#                 by=c("h1","h2","h3","h4","h5"), all.x=TRUE)
# data_1 <- data_1[,c(6:23,1:5,24:35)]
# data_1 <- data_1[order(data_1$zip,data_1$age,data_1$sex,data_1$race),]

#compute v(gamma) =cos/E(cos|X1,X2,R0=1)
#E(cos|zip,age,sex,race,R0=1) or just E(cos|zip,R0=1) if our DAG indeed holds (if only shadow var holds, then it is E(cos|zip,age,sex,R0=1))
#so for precaution, we put them all in and compute E(cos|zip,age,sex,race,R0=1).
# mod <- glm(cos_fit ~ long_s+lat_s+factor(race_imp)+factor(age)+factor(sex), data = subset(data_1, R0==1)) #full Xobs
# mod <- glm(cos_fit ~ long_s+lat_s+                 factor(age)+factor(sex), data = subset(data_1, R0==1)) #reduced 1: with shadow (remove race)
# mod <- glm(cos_fit ~ long_s+lat_s, data = subset(data_1, R0==1))  #reduced 2: with shadow+DAG assumption (remove race,age,sex)

# data_1$cos_E <- predict(mod, data_1[,c(13,12,14,5,6)]) #Expectation of cosine in CC
# data_1$ratio <- data_1$cos_fit/data_1$cos_E  #density ratio =cosine/E(cosine|)
# data_1$ratio <- data_1$cos_fit_c/data_1$cos_E  #density ratio =cosine/E(cosine|)

#########################################################################################################
#note, for one specific DAG, imputation model for Y becomes: 
# f(hosp|zip,age,sex,race,R0=0)=f(hosp|zip,age,sex,race,R0=1)*cosine(zip,age,sex,hosp), or
# f(hosp|zip,age,sex,race,R0=0)=f(hosp|zip,age,sex,race,R0=1)*cosine(zip,hosp)
#impute  Y 
# data_1$ID <- seq.int(nrow(data_1))
# test_2 <- subset(data_1, R0==0, select=c(ID,hosp,age,sex,long_s,lat_s,race_imp,R0,R1))

#compute density for f(Y|X1,X2,R0=0) =f(Y|X1,X2,R0=1)*cos/E(cos|X1,X2,R0=1)
# coef <- glm(hosp ~long_s+lat_s+age+sex+race_imp,family=binomial(link='logit'), data=subset(data_1,R0==1))$coefficient
# fit <- glm(hosp ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),family=binomial(link='logit'), data=subset(data_1,R0==1))
# fit <- glm(hosp ~long_s+lat_s+age+sex+race_imp,family=binomial(link='logit'), data=subset(data_1,R0==1))
# fit_f1 <- gam(hosp ~ s(long_s)+s(lat_s)+factor(age)+factor(sex)+factor(race_imp),
#            method = "REML", family=binomial, data=subset(data_1,R0==1))
# fit_f1 <- glm(hosp ~ long_s + lat_s + factor(race_imp) + factor(age) + factor(sex),
#               data   = subset(data_1, R0 == 1), family = binomial(link = "logit"))

# cos_Exp <- predict(mod, test_2[,c(5,6,3,4,7)])  #full Xobs
# cos_Exp <- predict(mod, test_2[,c(5,6,3,4)])  #only shadow
# cos_Exp <- predict(mod, test_2[,c(5,6)])  #shadow+DAG

# h <- rep(NA)
# Dens <- function (hosp){
#   for (j in 1:J){
#     h[j] <- exp(-sum(hosp_s^2+lat_ss^2+long_ss^2))*(hosp_s^lambda[j,1])*(lat_ss^lambda[j,2])*(long_ss^lambda[j,3])
#   }
#   # return (((1/(1+exp(-(coef[1]+coef[2]*long_s+coef[3]*lat_s+coef[4]*age+coef[5]*sex+coef[6]*race_imp))))*(hosp) +
#   #          (1-(1/(1+exp(-(coef[1]+coef[2]*long_s+coef[3]*lat_s+coef[4]*age+coef[5]*sex+coef[6]*race_imp)))))*(1-hosp))*sum(h*ls$coefficients,na.rm = TRUE) /cos_E)
#   return (((1/(1+exp(-(predict))))*(hosp) +
#              # (1-(1/(1+exp(-(predict)))))*(1-hosp))*sum(h*ls$coefficients,na.rm = TRUE) /cos_E)
#              (1-(1/(1+exp(-(predict)))))*(1-hosp))*sum(h*ls$coefficients,na.rm = TRUE))
# }
# 
# freq <- data.frame(ID=1:(length(unique(data_1$hosp))*length(unique(data_1$lat_s))*length(unique(data_1$long_s))),hosp=NA,lat_s=NA,long_s=NA)
# freq[,2:4] <- crossing(unique(data_1$hosp),unique(data_1$lat_s),unique(data_1$long_s))
# for (i in 1:length(freq$hosp)){
#   freq[i,c(5,6,7)] <- as.numeric(solve(expm::sqrtm(M_cov))%*%t(freq[i,c(2,3,4)]-M_mu))
# }

#impute hosp
# y_list <- data.frame(ID=1:2,hosp=0:1,density=NA)
# test_2_simp <- test_2[,-1] %>% dplyr::count(hosp,age,sex,long_s,lat_s,race_imp,R0,R1)
# num <- test_2_simp$n
# test_2_simp <- test_2_simp[,-9]
# test_2_simp <- test_2_simp[order(test_2_simp$hosp,test_2_simp$age,test_2_simp$sex,test_2_simp$long_s,test_2_simp$lat_s,test_2_simp$race_imp,test_2_simp$R0,test_2_simp$R1),]
# list <- list()

# y_list <- data.frame(ID=1:2,hosp=0:1,density=NA)
# test_2 <- subset(data_1, R0==0, select=c(ID,hosp,age,sex,long_s,lat_s,race_imp,R0,R1))
# test_2_simp <- unique(test_2[,-1])
# for (i in 1:length(test_2_simp$hosp)){
#   predict <- predict(fit, test_2_simp[i,c(4,5,2,3,6)])
#   # long_s <- test_2_simp$long_s[i]
#   # lat_s <- test_2_simp$lat_s[i]
#   # age <- test_2_simp$age[i]
#   # sex <- test_2_simp$sex[i]
#   # race_imp <- test_2_simp$race_imp[i]
#   
#   # cos_E <- cos_Exp[i]
#   #note, setting cos_E to any positive constant is fine, as this term does not vary as y varies
#   #the reason why the predicted cos_E is negative is likely due to predicting a outlier in the reg
#   # if (cos_E<0) cos_E <- 0.001
#   
#   #for hosp=0
#   temp <- subset(freq,long_s==test_2_simp$long_s[i] & lat_s==test_2_simp$lat_s[i] & is.na(hosp)==FALSE)
#   hosp_s <- subset(temp, hosp==0)$V5
#   lat_ss<- subset(temp, hosp==0)$V6
#   long_ss <- subset(temp, hosp==0)$V7
#   y_list[1,3] <- Dens(0)
#   #for hosp=1
#   hosp_s <- subset(temp, hosp==1)$V5
#   lat_ss<- subset(temp, hosp==1)$V6
#   long_ss <- subset(temp, hosp==1)$V7
#   y_list[2,3] <- Dens(1)
#   
#   y_list[,3] <- ifelse(y_list[,3]<0,0,y_list[,3])
#   
#   #draw k data points for missing Y of each subejct
#   if (y_list[1,3] ==0 & y_list[2,3] ==0) {
#     test_2_simp[i, 9:(9+k-1)] <- sample(y_list[,2],k,replace=TRUE,prob=c(0.1,0.1)) #randomly impute
#     test_2_simp$flag[i] <- 1
#   }else {  
#     test_2_simp[i, 9:(9+k-1)] <- sample(y_list[,2],k,replace=TRUE,prob=y_list[,3])
#     test_2_simp$flag[i] <- 0
#   }
#   
#   # #draw k data points for missing Y of each subejct
#   # if (y_list[1,3] ==0 & y_list[2,3] ==0) {
#   #   list[[i]] <-  sample(y_list[,2],k*num[i],replace=TRUE,prob=c(0.1,0.1)) #randomly impute
#   #   test_2_simp$flag[i] <- 1
#   # }else {  
#   #   list[[i]] <-  sample(y_list[,2],k*num[i],replace=TRUE,prob=y_list[,3])
#   #   test_2_simp$flag[i] <- 0
#   # }
# }
# # table(test_2_simp$flag)
# test_2 <- merge(x=test_2,y=test_2_simp, 
#                 by=c("hosp","age","sex","long_s","lat_s","race_imp","R0","R1"), all.x = TRUE)
# coeff <- data.frame(sample=t,data=1:k, mu=NA,sd=NA,mu_se=NA,diff=NA,
#                     hosp_r01=NA,hosp_r02=NA,hosp_r03=NA,hosp_r11=NA,hosp_r12=NA,hosp_r13=NA)
# mi <- merge(x=subset(data_1,select=c(ID,hosp,long_s,lat_s,age,sex,race_imp,R0,R1)),
#             y=subset(test_2,select=c(ID,V9:V58)),
#             # y=subset(test_2,select=c(ID,V10:V59)),
#             by.x = "ID", all.x = TRUE, all.y = TRUE)
# mi$hosp_r <- NA
# for (kk in 1:k){
#   mi$hosp_r <- ifelse(mi$R0 ==0, mi[,10+kk-1],mi$hosp)
#   # mi <- mi[,c(1,55,2:54)]
#   coeff$mu[kk] <- mean(mi$hosp_r)
#   coeff$sd[kk] <- sd(mi$hosp_r)
#   
#   #missing% of hosp in true hosp=1 vs. true hosp=0
#   # prop <- mi %>% dplyr::count(hosp_r,R0)
#   # prop <- group_by(prop,hosp_r) %>% mutate(percent = n/sum(n))
#   # coeff$diff[kk] <- prop$percent[3] - prop$percent[1] #missing% of hosp in true hosp=1 vs. true hosp=0
#   # 
#   #coefficient for hosp in R0 missing model (expect to see negative)
#   # coeff$hosp_r01[kk] <- glm(R0 ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp)+factor(hosp_r),family=binomial(link='logit'), data=mi)$coefficients[9]
#   # coeff$hosp_r02[kk] <- glm(R0 ~long_s+lat_s+factor(hosp_r),family=binomial(link='logit'), data=mi)$coefficients[4]
#   # coeff$hosp_r03[kk] <- glm(R0 ~factor(hosp_r),family=binomial(link='logit'), data=mi)$coefficients[2]
#   # 
#   # coeff$hosp_r11[kk] <-  glm(R1 ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp)+factor(hosp_r)+R0,family=binomial(link='logit'), data=mi)$coefficient[9]
#   # coeff$hosp_r12[kk] <-  glm(R1 ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp)+factor(hosp_r),family=binomial(link='logit'), data=mi)$coefficient[9]
#   # coeff$hosp_r13[kk] <-  glm(R1 ~long_s+lat_s+factor(hosp_r),family=binomial(link='logit'), data=mi)$coefficient[4]
#   # 
#   #outcome model
#   coeff[kk,10:17] <-  glm(hosp_r ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),family=binomial(link='logit'), data=mi)$coefficients
# }

# apply(coeff,2,mean)
# 
# tab <- mi %>% dplyr::count(race_imp,hosp_r)
# tab1 <- group_by(tab, race_imp) %>% mutate(percent = n/sum(n))
# tab1
# 
# glm(hosp_r ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),family=binomial(link='logit'), data=mi)$coefficients
# sumamry(glm(hosp_r ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),family=binomial(link='logit'), data=mi))
# glm(hosp ~long_s+lat_s+factor(age)+factor(sex)+factor(race2),family=binomial(link='logit'), data=data_1)$coefficients



miiii[[b]][[t]] <- data_1


# 把之前的temporaty data都remove掉
# remove(fit)
# remove(freq)
# remove(freq_full)
# remove(freq1)
# remove(H)
# remove(lambda)
# remove(ls)
# remove(mi)
# remove(mod)
# remove(prop)
# remove(pseudo)
# remove(tem)
# remove(temp)
# remove(test_2)
# remove(test_2_simp)
# remove(y_list)
# remove(combi)
# remove(cos_E)
# remove(cos_Exp)
# remove(h)
# remove(cc)
# remove(coeff)
# remove(data_1)
# remove(data_22)

}#10 analyses done for one bootstrapped data


data1[[b]] <- data_1_bs
# summary[[b]] <- summary_coef

remove(data_1_bs)

}
end.time <- Sys.time()
time.taken <- end.time - start.time
time.taken


