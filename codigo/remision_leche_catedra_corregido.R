# ============================================================================
# Proyecto final - Remision de leche
# ============================================================================
paquetes <- c("readxl", "forecast", "tseries")
faltantes <- paquetes[!(paquetes %in% rownames(installed.packages()))]
if (length(faltantes) > 0) install.packages(faltantes, repos = "https://cloud.r-project.org")
invisible(lapply(paquetes, library, character.only = TRUE))

options(scipen = 999)
dir.create("figuras", showWarnings = FALSE)
dir.create("resultados", showWarnings = FALSE)

archivo <- "Series (1).xlsx"
datos <- read_excel(archivo, sheet = "Remisión de leche")
names(datos) <- c("Fecha", "Remision")
datos$Fecha <- as.Date(datos$Fecha)
datos <- datos[order(datos$Fecha), ]
serie <- ts(datos$Remision, start = c(2002, 1), frequency = 12)
w <- log(serie)
d12w <- diff(w, lag = 12)

# ADF: complemento para estudiar raiz unitaria regular.
# H0: existe raiz unitaria. No se utiliza para afirmar por si solo raiz unitaria estacional.
adf_log <- adf.test(w, k = 14)
adf_d12 <- adf.test(d12w, k = 12)
write.csv(data.frame(Serie=c("log(Remision)", "D12 log(Remision)"),
                     Estadistico_ADF=c(adf_log$statistic, adf_d12$statistic),
                     p_valor=c(adf_log$p.value, adf_d12$p.value)),
          "resultados/adf_transformaciones.csv", row.names=FALSE)

# Grafico anual y transformaciones
anios <- seq(as.Date("2002-01-01"), as.Date("2025-01-01"), by="year")
lineas_anuales <- function() abline(v=anios, col="gray80", lty=3)
png("figuras/01_evolucion.png", width=1800, height=720, res=170)
plot(datos$Fecha, datos$Remision/1e6, type="l", lwd=2,
     xlab="Fecha", ylab="Millones de unidades originales",
     main="Evolucion mensual de la remision de leche")
lineas_anuales(); grid(); dev.off()

# Identificacion por FAC/FACP de D12 log(Remision)
# Se muestran 38 rezagos para abarcar tres ciclos anuales completos:
# los rezagos estacionales relevantes son 12, 24 y 36.
# Arriba se presenta FAC y abajo FACP; no se usan paneles ampliados separados.
acf_obj <- acf(d12w, lag.max=38, plot=FALSE)
pacf_obj <- pacf(d12w, lag.max=38, plot=FALSE)
rezagos <- 1:38
conf <- 1.96/sqrt(length(d12w))

graf_cor <- function(valores, titulo) {
  plot(rezagos, valores, type="h", xlim=c(.5,38.5), ylim=c(-.35,.9),
       lwd=1.25, xlab="Rezago (meses)", ylab="Correlacion", main=titulo)
  points(rezagos, valores, pch=19, cex=.6)
  abline(h=0, lwd=.8)
  abline(h=c(-conf,conf), lty=2, col="gray45")
  abline(v=c(12,24,36), lty=3, col="gray45")
  text(c(12,24,36)+.2, .82, labels=c("12","24","36"),
       col="gray45", cex=.8, pos=4)
  grid()
}

png("figuras/04_fac_fpac.png", width=2200, height=1500, res=170)
par(mfrow=c(2,1), mar=c(3.8,4.5,3,1), oma=c(1,0,1,0))
graf_cor(as.numeric(acf_obj$acf[-1]), "FAC de D12 log(Remision): rezagos 1 a 38")
graf_cor(as.numeric(pacf_obj$acf[-1]), "FACP de D12 log(Remision): rezagos 1 a 38")
mtext("Identificacion de la dependencia temporal", outer=TRUE, line=.1, cex=1.2)
par(mfrow=c(1,1)); dev.off()

# Validacion: se reserva mayo-2023 a abril-2024.
train_log <- window(w, end=c(2023,4))
test <- window(serie, start=c(2023,5), end=c(2024,4))

m1 <- Arima(train_log, order=c(1,0,0), seasonal=list(order=c(0,1,1), period=12), method="ML")
m2 <- Arima(train_log, order=c(0,0,1), seasonal=list(order=c(0,1,1), period=12), method="ML")
m3 <- Arima(train_log, order=c(1,0,1), seasonal=list(order=c(1,1,0), period=12), method="ML")
m_bsm <- StructTS(train_log, type="BSM")

mse_rmse <- function(obs, pred) {
  e <- as.numeric(obs) - as.numeric(pred)
  c(ECM=mean(e^2), RMSE=sqrt(mean(e^2)))
}
fc1 <- forecast(m1,h=12); fc2 <- forecast(m2,h=12); fc3 <- forecast(m3,h=12)
fc_bsm <- forecast(m_bsm,h=12)
comparacion <- rbind(
  "SARIMA(1,0,0)(0,1,1)[12]"=mse_rmse(test, exp(fc1$mean)),
  "SARIMA(0,0,1)(0,1,1)[12]"=mse_rmse(test, exp(fc2$mean)),
  "SARIMA(1,0,1)(1,1,0)[12]"=mse_rmse(test, exp(fc3$mean)),
  "Estructural BSM (secundario)"=mse_rmse(test, exp(fc_bsm$mean))
)
write.csv(comparacion, "resultados/comparacion_modelos.csv")

# Seleccion: se considera ECM/RMSE, significancia individual, parsimonia y diagnostico.
# El modelo m3 contiene un MA regular no significativo.
modelo_final <- Arima(w, order=c(1,0,0), seasonal=list(order=c(0,1,1), period=12), method="ML")
co <- coef(modelo_final); se <- sqrt(diag(modelo_final$var.coef))
coeficientes <- data.frame(Parametro=names(co), Estimacion=co, Error_estandar=se,
                           p_valor_aprox=2*pnorm(abs(co/se), lower.tail=FALSE))
write.csv(coeficientes, "resultados/coeficientes_modelo_final.csv", row.names=FALSE)

res <- na.omit(residuals(modelo_final))
lb12 <- Box.test(res, lag=12, type="Ljung-Box", fitdf=length(co))
lb24 <- Box.test(res, lag=24, type="Ljung-Box", fitdf=length(co))
write.csv(data.frame(Prueba=c("Ljung-Box (12)","Ljung-Box (24)"),
                     Estadistico=c(lb12$statistic,lb24$statistic),
                     p_valor=c(lb12$p.value,lb24$p.value)),
          "resultados/diagnostico_ljung_box.csv", row.names=FALSE)

# Pronostico principal a 12 meses.
fc_final <- forecast(modelo_final, h=12, level=c(80,95))
fechas_12 <- seq(as.Date("2024-05-01"), by="month", length.out=12)
pronosticos <- data.frame(Fecha=fechas_12, Pronostico_puntual=exp(fc_final$mean),
                          LI80=exp(fc_final$lower[,1]), LS80=exp(fc_final$upper[,1]),
                          LI95=exp(fc_final$lower[,2]), LS95=exp(fc_final$upper[,2]))
write.csv(pronosticos,"resultados/pronosticos_12_meses.csv",row.names=FALSE)

# Anexo: fan chart de 36 meses. Es para comunicar incertidumbre, no para validar.
fc36 <- forecast(modelo_final, h=36, level=c(50,70,80,90,95))
fechas_36 <- seq(as.Date("2024-05-01"), by="month", length.out=36)
png("figuras/08_fan_chart_anexo.png", width=1800, height=960, res=170)
plot(datos$Fecha, datos$Remision/1e6, type="l", xlim=range(c(as.Date("2019-05-01"),fechas_36)),
     ylim=range(c(datos$Remision, exp(fc36$lower), exp(fc36$upper))/1e6),
     xlab="Fecha", ylab="Millones de unidades originales", main="Fan chart a 36 meses")
# Construir bandas de la mas amplia a la mas estrecha
levels <- c(95,90,80,70,50)
for (i in seq_along(levels)) {
  idx <- which(c(50,70,80,90,95)==levels[i])
  polygon(c(fechas_36,rev(fechas_36)), c(exp(fc36$lower[,idx])/1e6, rev(exp(fc36$upper[,idx])/1e6)),
          border=NA, col=adjustcolor("steelblue", alpha.f=0.06+i*0.04))
}
lines(fechas_36,exp(fc36$mean)/1e6,lwd=2,lty=2,col="steelblue")
abline(v=as.Date("2024-04-01"),lty=3); dev.off()
