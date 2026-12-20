
# Importing processed data and applying log on vars
require(cluster)
ea <- read.csv("data/processed/processed_nasa_exoplanet_archive.csv")
vars <- c("pl_orbper", "pl_rade", "pl_masse", "st_teff", "st_rad", "st_mass")
log_vars <- paste0("log_", vars)
for (i in seq_along(log_vars)){
  ea[log_vars[i]] <- log(ea[,i+2])
}

# EDA: Pairs plot log columns

pairs(ea[log_vars], na.omit=TRUE)
R <- cor(ea[log_vars], use = "pairwise.complete.obs")
round(R,2)

# We see a slight positive correlation between the planets with a bigger radius,
# which seem to have a bigger mass in average. There is also, but less strongly,
# a soft positive correlation between the orbiting period and the mass.

# EDA: Boxplot

boxplot(ea[log_vars], na.omit=TRUE)

# Cleaning pl_orbper, pl_rade data and clustering using HC methods and k-means

d <- ea[!is.na(ea$log_pl_orbper) & !is.na(ea$log_pl_rade),]
x <- cbind(logP = d$log_pl_orbper,
           logR = d$log_pl_rade)
x <- scale(x)

plot_hc_km_cl <- function(d, x, cl){
  par(mfrow = c(1,4))
  for (i in c("ward.D2", "complete", "single")){
    hc <- hclust(dist(x), method=i)
    cl_name <- paste0("cluster_",i)
    #plot(hc, hang=-1, main="")
    #rect.hclust(hc, k=4, border=2:5)
    d[[cl_name]] <- cutree(hc, k=cl)
    plot(d$pl_orbper, d$pl_rade, col = d[[cl_name]] + 1, log = "xy",
         pch=19, cex=0.5, main = i, xlab = "Umlaufzeit [Tage]",
         ylab = "Radius [Erdradien]")
    abline(h = c(1.25, 2, 6), lty = 2)
  }
  par(mfrow = c(1,1))
  return(d)
}

d <- plot_hc_km_cl(d, x, 8)

si <- silhouette(d$cluster_ward.D2, dist(x))
plot(si, border=NA)
range(d$cluster_ward.D2)
View(d)


set.seed(1)
cl <- kmeans(x, 4)
d$cluster_km <- cl$cluster

plot(d$pl_orbper, d$pl_rade, col = d$cluster_km, pch=19, cex=0.5,
     main = "K-means", xlab = "Umlaufzeit [Tage]",
     ylab = "Radius [Erdradien]")
abline(h = c(1.25, 2, 6), lty = 2)



par(mfrow = c(1,1))
pairs(ea[,3:8], col = d$cluster_km, na.omit=TRUE)
si <- silhouette(d$cluster_km, dist(x))
plot(si)
View(d)

# Cluster 4 shows a high silhouette level of 0.62, which might indicate that the
# differences inbetween this group are not so big and that they are similar. 
# After checking 5 of them in the internet I confirm they belong to the type of
# exoplanets: Gas giant. (BD-14 3065 b, CoRoT-13 b, HAT-P-17 b, HATS-22 b,
# K2-107 b)

# Cluster 1 has level of 0.41, which is not a too accurate cluster, after
# checking 5 random taken exoplanets (K2-136 c, HD 15906 c, EPIC 206317286 c, 
# CoRoT-24 c, AU Mic b), I see that they are in between neptune-like planets and
# super earths.

# The clustering could be done with more variables, maybe then there is a better
# quality of clustering. I will try it with pl_mass also:

d <- ea[!is.na(ea$pl_orbper) & !is.na(ea$pl_rade) & !is.na(ea$pl_masse),]

x <- cbind(logP = d$pl_orbper,
           logR = d$pl_rade,
           logM = d$pl_masse)
x <- scale(x)

set.seed(1)
cl <- kmeans(x, 4)
d$cluster_km <- cl$cluster

plot(d$pl_orbper, d$pl_rade, log="xy", col = d$cluster_km, pch=19, cex=0.5,
     main = "K-means", xlab = "Umlaufzeit [Tage]",
     ylab = "Radius [Erdradien]")

par(mfrow = c(1,1))
si <- silhouette(d$cluster_km, dist(x))
plot(si)


# Quality goes down.

#str(dend) Do not run it!
