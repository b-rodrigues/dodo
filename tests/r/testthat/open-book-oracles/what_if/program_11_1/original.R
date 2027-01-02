# Extracted from remlapmot/cibookex-r R companion, Program 11.1
A <- c(1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0)
Y <- c(200, 150, 220, 110, 50, 180, 90, 170, 170, 30,
       70, 110, 80, 50, 10, 20)

plot(A, Y)
summary(Y[A == 0])
summary(Y[A == 1])

A2 <- c(1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4)
Y2 <- c(110, 80, 50, 40, 170, 30, 70, 50, 110, 50, 180,
        130, 200, 150, 220, 210)

plot(A2, Y2)
summary(Y2[A2 == 1])
summary(Y2[A2 == 2])
summary(Y2[A2 == 3])
summary(Y2[A2 == 4])
