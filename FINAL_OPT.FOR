************************************************************************
************************************************************************
**                                                                    **
** ESTE PROGRAMA RESOLVE PROBLEMAS VISCOELASTODINÂMICOS ESTACIONÁRIOS **
**                                                                    **
**    AXISIMÉTRICOS PELO MÉTODO DOS ELEMENTOS DE CONTORNO, USANDO     **
**                                                                    **
**                     ELEMENTOS CONSTANTES                           **
**                                                                    **
************************************************************************
**                                                                    **
** PROGRAMA "AXIDIN.FOR"                                              **
**                                                                    **
** RONALDO CARRION / EUCLIDES DE MESQUITA NETO                        **
**                                                                    **
************************************************************************
************************************************************************
*
      PROGRAM MAIN
*
      INCLUDE 'COMMUN_OPT.FOR'
      PARAMETER (NDIM=100,NDIMXZ=101,NDIMD=200,NFRX=80,NPI=50)
      REAL*8 CX(NDIMXZ),CZ(NDIMXZ),CXM(NDIM),CZM(NDIM),FI(NDIMD)
      REAL*8 CXI(NPI),CZI(NPI)
      COMPLEX*16 ZH(NDIMD,NDIMD),ZG(NDIMD,NDIMD),ZFI(NDIMD),ZDFI(NDIMD)
      COMPLEX*16 ZDSOL(2*NPI)
      DIMENSION KODE(NDIMD),AFR(NFRX)
*
* PARÂMETROS ESPECIFICADORES DOS NÚMEROS DE UNIDADE (ARQUIVO) DE E/S
*
      INP=15
      IPR=16
*
      OPEN(UNIT=7,FILE='ebff64f1.dat',STATUS='OLD')
      WRITE(*,*) '==============================================='
      WRITE(*,*) ' AXIDIN - Elementos de Contorno Axisimetrico'
      WRITE(*,*) '==============================================='
      WRITE(*,*) 'Calculando matrizes estaticas (ESTAXI)...'
      OPEN(UNIT=INP,FILE='ebff64f2.dat',STATUS='OLD')
      OPEN(UNIT=IPR,FILE='s129fm.dat',STATUS='unknown')
      open(UNIT=8,FILE='s129ffa.dat',STATUS='unknown')
      open(UNIT=9,FILE='s129fri.dat',STATUS='unknown')
*
* ACIONA ROTINA QUE CALCULA AS MATRIZES [H] E [G] DO PROBLEMA ESTÁTICO
*
      CALL ESTAXI
      WRITE(*,*) 'Matrizes estaticas concluidas.'
      CALL INIT_GAUSSDYN
      WRITE(*,*) 'Quadratura de Gauss inicializada.'
*
* ACIONA ROTINA QUE LÊ OS DADOS DE ENTRADA
*
      CALL INPUTEC (CX,CZ,CXI,CZI,KODE,FI,NFR,AFR,NDIMXZ,NDIMD,NPI,NFRX)
      WRITE(*,*) 'Iniciando calculo das 129 frequencias...'
      DO 12 I=1,NFR
      FR=AFR(I)
      IF (MOD(I,5).EQ.1 .OR. I.EQ.NFR) THEN
         WRITE(*,9001) I, NFR, FR, (FLOAT(I-1)/FLOAT(NFR))*100.0
      ENDIF
 9001 FORMAT(' -> Frequencia ',I3,'/',I3,' (f = ',F9.5,') [',F5.1,'%]')
*
* ACIONA ROTINA QUE CALCULA AS MATRIZES [H] E [G] E
*
* MONTA O SISTEMA [A] {X} = [F]      
*
      CALL HGMATEC (CX,CZ,CXM,CZM,ZH,ZG,FI,ZFI,ZDFI,KODE,NDIM,NDIMXZ,
     $NDIMD)
*
* ACIONA ROTINA QUE RESOLVE O SISTEMA DE EQUAÇÕES
*
      CALL SLNPD (ZG,ZDFI,2*NE)
*
* ACIONA ROTINA QUE CALCULA OS DESLOCAMENTOS DOS PONTOS INTERNOS
*
      CALL INTEREC (CXI,CZI,CX,CZ,ZFI,ZDFI,KODE,ZDSOL,NDIMXZ,NDIMD,NPI)      
*
* ACIONA ROTINA QUE IMPRIME TODAS AS VARIÁVEIS
*
      CALL OUTPTEC (CXM,CZM,ZFI,ZDFI,CXI,CZI,ZDSOL,NDIM,NDIMD,NPI)
 12   CONTINUE      
*                 
      CLOSE (7)
      CLOSE (INP)          
      CLOSE (IPR)
	close (8)   
	close (9)
      STOP
      END
*
*#######################################################################
*#######################################################################
*                   FIM DO PROGRAMA PRINCIPAL                          #
*#######################################################################
*#######################################################################
*
************************************************************************
*                                                                      *
*      ESTA SUBROTINA LÊ E IMPRIME OS DADOS DO ARQUIVO DE ENTRADA      *
*                                                                      *
************************************************************************
*
      SUBROUTINE INPUTEC (CX,CZ,CXI,CZI,KODE,FI,NFR,AFR,NDIMXZ,NDIMD,NPI
     $,NFRX)
*
      INCLUDE 'COMMUN_OPT.FOR'
      CHARACTER*75 TITULO
      REAL*8 CX(NDIMXZ),CZ(NDIMXZ),FI(NDIMD)
      REAL*8 CXI(NPI),CZI(NPI)
      DIMENSION KODE(NDIMD),AFR(NFRX)
*
      WRITE(IPR,100)
 100  FORMAT(/' ',79('*'))
*
* LEITURA DO TÍTULO DO TRABALHO
*
      READ(INP,'(A)')TITULO
      WRITE(IPR,'(A)')TITULO
*
* LEITURA DO NÚMERO DE NÓS E DAS PROPRIEDADES DO MATERIAL
*
      READ(INP,*)NE,L,RNU,DAM,RHO,NFR 
      WRITE(IPR,200)NE,E,L,RNU,DAM,RHO,NFR      
 200  FORMAT(//'DADOS'//2X,'NUMERO DE ELEMENTOS DE CONTORNO= ',I3/
     $2X,'MODULO DE YOUNG= 'D14.7/
     $2X,'NUMERO DE PONTOS INTERNOS= ',I3/ 
     $2X,'COEFICIENTE DE POISSON= ',D14.7/
     $2X,'COEFICIENTE DE AMORTECIMENTO= ',D14.7/
     $2X,'DENSIDADE DE MASSA= ',D14.7/
     $2X,'NUMERO DE FREQUENCIAS= ',I3)
*
      RMU=E/(2.D0*(1.D0+RNU))
      rge=rmu
      ZGE=DCMPLX(RGE,RGE*2.D0*DAM)
      ZCS=CDSQRT(ZGE/RHO)
      ZCP=ZCS*DSQRT((2.D0-2.D0*RNU)/(1.D0-2.D0*RNU))
*
* LEITURA DAS FREQÜÊNCIAS
*
      READ(INP,*) (AFR(I),I=1,NFR)
      WRITE(IPR,250) (AFR(I),I=1,NFR)
 250  FORMAT(/2X,'FREQUENCIAS'/5(2X,D14.7))
*
* LEITURA DAS COORDENADAS DOS PONTOS EXTREMOS DOS ELEMENTOS DE CONTORNO
* NAS DIREÇÕES 'RO' E 'Z'
*
      WRITE(IPR,300)
 300  FORMAT(//2X,'COORDENADAS DOS PONTOS EXTREMOS DOS ELEMENTOS DE CONT
     $ORNO'//4X,'PONTO',10X,'RO',18X,'Z')
      READ(INP,*)(CX(I),CZ(I),I=1,NE+1)
      DO 10 I=1,NE+1
 10   WRITE(IPR,400)I,CX(I),CZ(I)
 400  FORMAT(4X,I3,2(5X,D14.7))
*
* LEITURA DAS CONDIÇÕES DE CONTORNO ARMAZENADAS NO VETOR FI(I)
* SE KODE(I)=0; FI(I) CONTÉM O VALOR DO DESLOCAMENTO
* SE KODE(I)=1; FI(I) CONTÉM O VALOR DA "TRACTION"
*
      WRITE(IPR,500)
 500  FORMAT(//2X,'CONDICOES DE CONTORNO'//
     $16X,'VALOR CONHECIDO',16X,'VALOR CONHECIDO'/
     $5X,'NO',9X,'DIRECAO RO',8X,'CODIGO',8X,'DIRECAO Z',8X,'CODIGO')
      DO 20 I=1,NE
      READ(INP,*)KODE(2*I-1),FI(2*I-1),KODE(2*I),FI(2*I)
 20   WRITE(IPR,600)I,FI(2*I-1),KODE(2*I-1),FI(2*I),KODE(2*I)
 600  FORMAT(3X,I3,8X,D14.7,8X,I1,8X,D14.7,8X,I1)
*
* LEITURA DAS COORDENADAS DOS PONTOS INTERNOS
*
      IF(L.EQ.0) GO TO 50
      READ(INP,*)(CXI(I),CZI(I),I=1,L) 
 50   RETURN
      END
************************************************************************
*                                                                      *
*         ESTA SUBROTINA CALCULA AS MATRIZES [H] E [G];                *
*                                                                      *
*        AINDA MONTA O SISTEMA DE EQUAÇÕES [A] {x} = {f}               *
*                                                                      *
************************************************************************
*
      SUBROUTINE HGMATEC (CX,CZ,CXM,CZM,ZH,ZG,FI,ZFI,ZDFI,KODE,NDIM,
     $NDIMXZ,NDIMD)
*
      INCLUDE 'COMMUN_OPT.FOR'
      REAL*8 CX(NDIMXZ),CZ(NDIMXZ),CXM(NDIM),CZM(NDIM),FI(NDIMD)
      COMPLEX*16 ZFI(NDIMD),ZDFI(NDIMD)
      COMPLEX*16 ZH(NDIMD,NDIMD),ZG(NDIMD,NDIMD)
      COMPLEX*16 ZHDIF(3,3),ZGDIF(3,3),ZH1(3,3),ZG1(3,3)
      COMPLEX*16 ZABEC(200,200),ZBBEC(200,200)
      DIMENSION KODE(NDIMD)   
*
* TRANSFORMAÇÃO DAS CONDIÇÕES DE CONTORNO EM NÚMEROS COMPLEXOS
*
      DO 2 I=1,NE
      ZFI(2*I-1)=DCMPLX(FI(2*I-1),0.D+0)
      ZFI(2*I)=DCMPLX(FI(2*I),0.D+0)
 2    CONTINUE
*
* TRANSFORMAÇÃO DAS MATRIZES [A] E [B] DO BECKER EM NÚMEROS COMPLEXOS
*
      DO 5 I=1,NE
         DO 5 J=1,NE
      ZABEC((2*I-1),(2*J-1))=DCMPLX(A((2*I-1),(2*J-1)),0.D0)
      ZABEC((2*I-1),(2*J))  =DCMPLX(A((2*I-1),(2*J)),0.D0)
      ZABEC((2*I),(2*J-1))  =DCMPLX(A((2*I),(2*J-1)),0.D0)
      ZABEC((2*I),(2*J))    =DCMPLX(A((2*I),(2*J)),0.D0)
*
      ZBBEC((2*I-1),(2*J-1))=DCMPLX(B((2*I-1),(2*J-1)),0.D0)
      ZBBEC((2*I-1),(2*J))  =DCMPLX(B((2*I-1),(2*J)),0.D0)
      ZBBEC((2*I),(2*J-1))  =DCMPLX(B((2*I),(2*J-1)),0.D0)
      ZBBEC((2*I),(2*J))    =DCMPLX(B((2*I),(2*J)),0.D0)
 5    CONTINUE
*
* CÁLCULO DAS COORDENADAS NODAIS E ARMAZENAMENTO NOS VETORES CXM E CZM
*
      DO 10 I=1,NE
      CXM(I)=(CX(I)+CX(I+1))/2.D+0
      CZM(I)=(CZ(I)+CZ(I+1))/2.D+0
 10   CONTINUE
*
* CÁLCULO DOS COEFICIENTES DAS MATRIZES [H] E [G]
*
      DO 30 I=1,NE
*     write(*,*) 'I',I
         DO 30 J=1,NE
         KK=J+1
         IF(I-J)20,25,20
*
 20   CALL EXTIEDC(CXM(I),CZM(I),CX(J),CZ(J),CX(KK),CZ(KK),ZH1,ZG1)
*
      ZH((2*I-1),(2*J-1))=ZH1(1,1)
      ZH((2*I-1),(2*J))  =ZH1(1,3)
      ZH((2*I),(2*J-1))  =ZH1(3,1)
      ZH((2*I),(2*J))    =ZH1(3,3)
*

      ZG((2*I-1),(2*J-1))=ZG1(1,1)
      ZG((2*I-1),(2*J))  =ZG1(1,3)
      ZG((2*I),(2*J-1))  =ZG1(3,1)
      ZG((2*I),(2*J))    =ZG1(3,3)
*
      GO TO 26
*
 25   CALL SINGC(CX(J),CZ(J),CX(KK),CZ(KK),ZHDIF,ZGDIF)
*
      ZH((2*I-1),(2*J-1))=ZHDIF(1,1)+ZABEC((2*I-1),(2*J-1))
      ZH((2*I-1),(2*J))  =ZHDIF(1,3)+ZABEC((2*I-1),(2*J))
      ZH((2*I),(2*J-1))  =ZHDIF(3,1)+ZABEC((2*I),(2*J-1))
      ZH((2*I),(2*J))    =ZHDIF(3,3)+ZABEC((2*I),(2*J))
*
      ZG((2*I-1),(2*J-1))=ZGDIF(1,1)+ZBBEC((2*I-1),(2*J-1))
      ZG((2*I-1),(2*J))  =ZGDIF(1,3)+ZBBEC((2*I-1),(2*J))
      ZG((2*I),(2*J-1))  =ZGDIF(3,1)+ZBBEC((2*I),(2*J-1))
      ZG((2*I),(2*J))    =ZGDIF(3,3)+ZBBEC((2*I),(2*J))
*
 26   CONTINUE
 30   CONTINUE
*
*      REORDENA AS COLUNAS DO SISTEMA DE EQUAÇÕES DE ACORDO COM AS     *
*                                                                      *
*      CONDIÇÕES DE CONTORNO E FORMA A MATRIZ [A] QUE É ARMAZENADA     *
*                                                                      *
*                            EM [G]                                    *
*
      NN=2*NE
      DO 50 J=1,NN
      IF(KODE(J))43,43,40
 40   DO 42 I=1,NN
         ZCH=ZG(I,J)
         ZG(I,J)=-ZH(I,J)
 42      ZH(I,J)=-ZCH
      GO TO 50
 43   DO 45 I=1,NN
 45   ZG(I,J)=ZG(I,J)*ZGE
 50   CONTINUE
*
*FORMA O LADO DIREITO DO SISTEMA (VETOR {f}) QUE É ARMAZENADO EM [ZDFI]*
*              
      DO 60 I=1,NN
      ZDFI(I)=(0.D+0,0.D+0)
         DO 60 J=1,NN
         ZDFI(I)=ZDFI(I)+ZH(I,J)*ZFI(J)
 60   CONTINUE
*
      RETURN
      END
************************************************************************
*                                                                      *
*  SUBROTINA QUE CALCULA OS COEFICIENTES DE [H] E [G] RELACIONANDO O   *
*                                                                      *
*     PONTO DE COLOCAÇÃO COM UM OUTRO ELEMENTO (ELEMENTOS FORA DAS     *
*                                                                      *
*             DIAGONAIS) USANDO QUADRATURA GAUSSIANA                   *
*                                                                      *
************************************************************************
*
      SUBROUTINE EXTIEDC(CXP,CZP,CX1,CZ1,CX2,CZ2,ZH1,ZG1)
*
      INCLUDE 'COMMUN_OPT.FOR'    
      COMPLEX*16 ZH1(3,3),ZG1(3,3)
      DIMENSION ZU(3,3),ZT(3,3),XAU(3),YAU(3),RN(3)
      CALL CLRZ(ZH1,9)
      CALL CLRZ(ZG1,9)
*
      CAX=(CX2-CX1)/2.D0
      CXM=(CX1+CX2)/2.D0
      CAZ=(CZ2-CZ1)/2.D0
      CZM=(CZ1+CZ2)/2.D0
*
      SL2=DSQRT(CAX**2+CAZ**2)
      RN3_CONST=(CX1-CX2)/(2.D0*SL2)
      RN_FAC=(CZ2-CZ1)/(2.D0*SL2)
*
      YAU(1)=CXP
      YAU(2)=0.D0
      YAU(3)=CZP
      PJACOB=SL2
*
      DO 10 II=1,16
         RO=CAX*GPG(II)+CXM
         CZG=CAZ*GPG(II)+CZM
         DO 20 JJ=1,64
            RN(1)=RN_FAC*COSTET64(JJ)
            RN(2)=RN_FAC*SINTET64(JJ)
            RN(3)=RN3_CONST
*
            CXG=RO*COSTET64(JJ)
            CYG=RO*SINTET64(JJ)
            XAU(1)=CXG
            XAU(2)=CYG
            XAU(3)=CZG
*
            CALL SF3DDAX(ZU,ZT,XAU,YAU,RN)
*
            CT1=WTG(II)*WTT64(JJ)*PJACOB*SJAC64(JJ)*RO
            C1=COSTET64(JJ)
            S1=SINTET64(JJ)
*
            ZH1(1,1)=ZH1(1,1)+(ZT(1,1)*C1+ZT(1,2)*S1)*CT1
            ZH1(1,2)=ZH1(1,2)+(-ZT(1,1)*S1+ZT(1,2)*C1)*CT1
            ZH1(1,3)=ZH1(1,3)+ZT(1,3)*CT1
            ZH1(2,1)=ZH1(2,1)+(ZT(2,1)*C1+ZT(2,2)*S1)*CT1
            ZH1(2,2)=ZH1(2,2)+(-ZT(2,1)*S1+ZT(2,2)*C1)*CT1
            ZH1(2,3)=ZH1(2,3)+ZT(2,3)*CT1
            ZH1(3,1)=ZH1(3,1)+(ZT(3,1)*C1+ZT(3,2)*S1)*CT1
            ZH1(3,2)=ZH1(3,2)+(-ZT(3,1)*S1+ZT(3,2)*C1)*CT1
            ZH1(3,3)=ZH1(3,3)+ZT(3,3)*CT1
*
            ZG1(1,1)=ZG1(1,1)+(ZU(1,1)*C1+ZU(1,2)*S1)*CT1
            ZG1(1,2)=ZG1(1,2)+(-ZU(1,1)*S1+ZU(1,2)*C1)*CT1
            ZG1(1,3)=ZG1(1,3)+ZU(1,3)*CT1
            ZG1(2,1)=ZG1(2,1)+(ZU(2,1)*C1+ZU(2,2)*S1)*CT1
            ZG1(2,2)=ZG1(2,2)+(-ZU(2,1)*S1+ZU(2,2)*C1)*CT1
            ZG1(2,3)=ZG1(2,3)+ZU(2,3)*CT1
            ZG1(3,1)=ZG1(3,1)+(ZU(3,1)*C1+ZU(3,2)*S1)*CT1
            ZG1(3,2)=ZG1(3,2)+(-ZU(3,1)*S1+ZU(3,2)*C1)*CT1
            ZG1(3,3)=ZG1(3,3)+ZU(3,3)*CT1
 20      CONTINUE
 10   CONTINUE
      RETURN
      END
      SUBROUTINE SF3DDAX (ZU,ZT,XAU,YAU,RN)
*
      INCLUDE 'COMMUN_OPT.FOR'
      DIMENSION ZU(3,3),ZT(3,3)
      DIMENSION XAU(3),YAU(3),RN(3),RC(3)
      DIMENSION DELTA(3,3)
      DATA DELTA/1.D0,0.D0,0.D0,0.D0,1.D0,0.D0,0.D0,0.D0,1.D0/
*
* CÁLCULO DO VETOR RAIO
*
      R=0.D0
      DO 10 I=1,3
      R=R+(XAU(I)-YAU(I))**2
 10   CONTINUE
      R=DSQRT(R)
*
* CÁLCULO DA DERIVADA DO VETOR RAIO
*
      DO 20 I=1,3
      RC(I)=(XAU(I)-YAU(I))/R
 20   CONTINUE
*
* CÁLCULO DA DERIVADA DO VETOR RAIO EM RELAÇÃO AO VETOR NORMAL
*
      DRN=0.D0
      DO 30 I=1,3
      DRN=DRN+RC(I)*RN(I)
 30   CONTINUE
*
* CONSTANTES USADAS NAS SOLUÇÕES FUNDAMENTAIS DINÂMICAS
*
      ZWI=DCMPLX(0.D0,FR)
      ZC0=(1.D0,0.D0)/(DCMPLX(4.D0*PI,0.D0)*ZGE)
      ZC1=(ZCP/ZCS)**2
      ZC2=(ZCS/ZCP)**2
      ZKP=-ZWI/ZCP
      ZKS=-ZWI/ZCS
      ZZP=ZKP*R
      ZZS=ZKS*R
      ZEZP=CDEXP(ZZP)
      ZEZS=CDEXP(ZZS)
      ZP2=ZZP*ZZP
      ZS2=ZZS*ZZS
*
      ZFHI=(1.D0+1.D0/ZS2-1.D0/ZZS)*ZEZS/R-
     @    ZC2*(1.D0/ZP2-1.D0/ZZP)*ZEZP/R
      ZCAPPA=(1.D0+3.D0/ZS2-3.D0/ZZS)*ZEZS/R-
     @      ZC2*(1.D0+3.D0/ZP2-3.D0/ZZP)*ZEZP/R
      ZFHIDR=(-2.D0+ZZS+3.D0/ZZS-3.D0/ZS2)*ZEZS/R**2-
     @       ZC2*(-1.D0+3.D0/ZZP-3.D0/ZP2)*ZEZP/R**2
      ZCAPPADR=(ZZS-4.D0+9.D0/ZZS-9.D0/ZS2)*ZEZS/R**2-
     @        ZC2*(ZZP-4.D0+9.D0/ZZP-9.D0/ZP2)*ZEZP/R**2
*
      ZAA=ZFHIDR-ZCAPPA/R
      ZBB=4.D0*ZCAPPA/R-2.D0*ZCAPPADR
      ZCC=(ZC1-2.D0)*(ZAA+5.D-1*ZBB-3.D0*ZCAPPA/R)-2.D0*ZCAPPA/R      
*
* SOLUÇÕES FUNDAMENTAIS [ZU(I,J) E ZT(I,J)]
*
      DO 40 I=1,3
      DO 40 J=1,3
      ZU(I,J)=ZC0*(ZFHI*DELTA(I,J)-ZCAPPA*RC(J)*RC(I))
      ZT(I,J)=(1.D0/(4.D0*PI))*((ZAA*(DRN*DELTA(I,J)+RC(J)*RN(I)))+
     $RC(I)*RC(J)*DRN*ZBB+RC(I)*RN(J)*ZCC)
 40   CONTINUE
      RETURN
      END
************************************************************************
*                                                                      *
*     ESTA SUBROTINA CALCULA A DIFERENÇA (DINÂMICA - ESTÁTICA)         *
*                                                                      * 
*      DOS COEFICIENTES DAS DIAGONAIS DAS MATRIZES [H] E [G]           *
*                                                                      *
*           (PONTO DE COLOCAÇÃO NO ELEMENTO INTEGRADO)                 *
*                                                                      *
************************************************************************
*
      SUBROUTINE SINGC(CX1,CZ1,CX2,CZ2,ZHDIF,ZGDIF)
*
      INCLUDE 'COMMUN_OPT.FOR'
      DIMENSION ZHDIF(3,3),ZGDIF(3,3),ZUDIF(3,3),ZTDIF(3,3)
      DIMENSION XAI(3),YAI(3),RN(3)
      CALL CLRZ (ZHDIF,9)
      CALL CLRZ (ZGDIF,9)
*
      CAX=(CX2-CX1)/2.D0
      CXM=(CX1+CX2)/2.D0
      CAZ=(CZ2-CZ1)/2.D0
      CZM=(CZ1+CZ2)/2.D0
*
      SL2=DSQRT(CAX**2+CAZ**2)
      RN3_CONST=(CX1-CX2)/(2.D0*SL2)
      RN_FAC=(CZ2-CZ1)/(2.D0*SL2)
*
      YAI(1)=CXM
      YAI(2)=0.D0
      YAI(3)=CZM
      PJACOB=SL2
*
      DO 10 II=1,16
         RO=CAX*GPG(II)+CXM
         CZG=CAZ*GPG(II)+CZM
         DO 20 JJ=1,128
            RN(1)=RN_FAC*COSTET128(JJ)
            RN(2)=RN_FAC*SINTET128(JJ)
            RN(3)=RN3_CONST
*
            CXG=RO*COSTET128(JJ)
            CYG=RO*SINTET128(JJ)
            XAI(1)=CXG
            XAI(2)=CYG
            XAI(3)=CZG
*
            CALL DIFSF3D (ZUDIF,ZTDIF,XAI,YAI,RN)
*
            CT1=WTG(II)*WTT128(JJ)*PJACOB*SJAC128(JJ)*RO
            C1=COSTET128(JJ)
            S1=SINTET128(JJ)
*
            ZHDIF(1,1)=ZHDIF(1,1)+(ZTDIF(1,1)*C1+ZTDIF(1,2)*S1)*CT1
            ZHDIF(1,2)=ZHDIF(1,2)+(-ZTDIF(1,1)*S1+ZTDIF(1,2)*C1)*CT1
            ZHDIF(1,3)=ZHDIF(1,3)+ZTDIF(1,3)*CT1
            ZHDIF(2,1)=ZHDIF(2,1)+(ZTDIF(2,1)*C1+ZTDIF(2,2)*S1)*CT1
            ZHDIF(2,2)=ZHDIF(2,2)+(-ZTDIF(2,1)*S1+ZTDIF(2,2)*C1)*CT1
            ZHDIF(2,3)=ZHDIF(2,3)+ZTDIF(2,3)*CT1
            ZHDIF(3,1)=ZHDIF(3,1)+(ZTDIF(3,1)*C1+ZTDIF(3,2)*S1)*CT1
            ZHDIF(3,2)=ZHDIF(3,2)+(-ZTDIF(3,1)*S1+ZTDIF(3,2)*C1)*CT1
            ZHDIF(3,3)=ZHDIF(3,3)+ZTDIF(3,3)*CT1
*
            ZGDIF(1,1)=ZGDIF(1,1)+(ZUDIF(1,1)*C1+ZUDIF(1,2)*S1)*CT1
            ZGDIF(1,2)=ZGDIF(1,2)+(-ZUDIF(1,1)*S1+ZUDIF(1,2)*C1)*CT1
            ZGDIF(1,3)=ZGDIF(1,3)+ZUDIF(1,3)*CT1
            ZGDIF(2,1)=ZGDIF(2,1)+(ZUDIF(2,1)*C1+ZUDIF(2,2)*S1)*CT1
            ZGDIF(2,2)=ZGDIF(2,2)+(-ZUDIF(2,1)*S1+ZUDIF(2,2)*C1)*CT1
            ZGDIF(2,3)=ZGDIF(2,3)+ZUDIF(2,3)*CT1
            ZGDIF(3,1)=ZGDIF(3,1)+(ZUDIF(3,1)*C1+ZUDIF(3,2)*S1)*CT1
            ZGDIF(3,2)=ZGDIF(3,2)+(-ZUDIF(3,1)*S1+ZUDIF(3,2)*C1)*CT1
            ZGDIF(3,3)=ZGDIF(3,3)+ZUDIF(3,3)*CT1
 20      CONTINUE
 10   CONTINUE
      RETURN
      END
      SUBROUTINE DIFSF3D (ZUDIF,ZTDIF,XAI,YAI,RN)
*
      INCLUDE 'COMMUN_OPT.FOR'
      DIMENSION ZUDIF(3,3),ZTDIF(3,3)
      DIMENSION XAI(3),YAI(3),RN(3),RC(3)
      DIMENSION DELTA(3,3)
      DATA DELTA/1.D0,0.D0,0.D0,0.D0,1.D0,0.D0,0.D0,0.D0,1.D0/
*
* CÁLCULO DO VETOR RAIO
*
      R=0.D0
      DO 10 I=1,3
      R=R+(XAI(I)-YAI(I))**2
 10   CONTINUE
      R=DSQRT(R)
*
* CÁLCULO DA DERIVADA DO VETOR RAIO
*
      DO 20 I=1,3
      RC(I)=(XAI(I)-YAI(I))/R
 20   CONTINUE
*
* CÁLCULO DA DERIVADA DO VETOR RAIO EM RELAÇÃO AO VETOR NORMAL
*
      DRN=0.D0
      DO 30 I=1,3
      DRN=DRN+RC(I)*RN(I)
 30   CONTINUE
*
* CONSTANTES USADAS NAS SOLUÇÕES FUNDAMENTAIS ESTÁTICAS
*
      C1=1.D0/(16.D0*PI*RMU*(1.D0-RNU))
      C2=3.D0-(4.D0*RNU)
      C3=-1.D0/(8.D0*PI*(1.D0-RNU))
      C4=1.D0-(2.D0*RNU)
*
* CONSTANTES USADAS NAS SOLUÇÕES FUNDAMENTAIS DINÂMICAS
*
      ZWI=DCMPLX(0.D0,FR)
      ZC0=(1.D0,0.D0)/(DCMPLX(4.D0*PI,0.D0)*ZGE)
      ZC1=(ZCP/ZCS)**2
      ZC2=(ZCS/ZCP)**2
      ZKP=-ZWI/ZCP
      ZKS=-ZWI/ZCS
      ZZP=ZKP*R
      ZZS=ZKS*R
      ZEZP=CDEXP(ZZP)
      ZEZS=CDEXP(ZZS)
      ZP2=ZZP*ZZP
      ZS2=ZZS*ZZS
*
      ZFHI=(1.D0+1.D0/ZS2-1.D0/ZZS)*ZEZS/R-
     @    ZC2*(1.D0/ZP2-1.D0/ZZP)*ZEZP/R
      ZCAPPA=(1.D0+3.D0/ZS2-3.D0/ZZS)*ZEZS/R-
     @      ZC2*(1.D0+3.D0/ZP2-3.D0/ZZP)*ZEZP/R
      ZFHIDR=(-2.D0+ZZS+3.D0/ZZS-3.D0/ZS2)*ZEZS/R**2-
     @       ZC2*(-1.D0+3.D0/ZZP-3.D0/ZP2)*ZEZP/R**2
      ZCAPPADR=(ZZS-4.D0+9.D0/ZZS-9.D0/ZS2)*ZEZS/R**2-
     @        ZC2*(ZZP-4.D0+9.D0/ZZP-9.D0/ZP2)*ZEZP/R**2
*
      ZAA=ZFHIDR-ZCAPPA/R
      ZBB=4.D0*ZCAPPA/R-2.D0*ZCAPPADR
      ZCC=(ZC1-2.D0)*(ZAA+5.D-1*ZBB-3.D0*ZCAPPA/R)-2.D0*ZCAPPA/R      
*
* DIFERENÇA DAS SOLUÇÕES FUNDAMENTAIS [ZUDIF(I,J) E ZTDIF(I,J)]
*
      DO 40 I=1,3
      DO 40 J=1,3
      ZUDIF(I,J)=ZC0*(ZFHI*DELTA(I,J)-ZCAPPA*RC(J)*RC(I))
     $-DCMPLX((C1/R)*(C2*DELTA(I,J)+RC(I)*RC(J)),0.D0)
      ZTDIF(I,J)=(1.D0/(4.D0*PI))*((ZAA*(DRN*DELTA(I,J)+RC(J)*RN(I)))+
     $RC(I)*RC(J)*DRN*ZBB+RC(I)*RN(J)*ZCC)
     $-DCMPLX((C3/(R*R))*((DRN*(C4*DELTA(I,J)+3.D0*RC(I)*RC(J)
     $))+(C4*RC(J)*RN(I)-RC(I)*RN(J))),0.D0)
 40   CONTINUE
      RETURN
      END  
************************************************************************
*                                                                      *
*      SUBROTINA QUE ZERA OS ELEMENTO DAS MATRIZES [G] E [H]           *
*                                                                      *
************************************************************************
*
      SUBROUTINE CLRZ (ZEL,N)
      COMPLEX*16 ZEL(N)
      DO 10 I=1,N
         ZEL(I)=DCMPLX(0.D0,0.D0)
 10   CONTINUE
      RETURN
      END
************************************************************************
*                                                                      *
* SUBROTINA QUE CONTÉM OS PONTOS DA QUADRATURA GAUSSIANA E PONDERAÇÕES *
*                                                                      *
*                         (N PONTOS)                                   *
*                                                                      *
************************************************************************
*
      SUBROUTINE GAULEG (X1,X2,X,W,N)
      IMPLICIT REAL*8 (A-H,O-Z)
      REAL*8 X1,X2,X(N),W(N)
      PARAMETER (EPS=3.D-14)
      M=(N+1)/2
      XM=0.5D0*(X2+X1)
      XL=0.5D0*(X2-X1)
      DO 12 I=1,M
        Z=DCOS(3.141592654D0*(I-.25D0)/(N+.5D0))
1       CONTINUE
          P1=1.D0
          P2=0.D0
          DO 11 J=1,N
            P3=P2
            P2=P1
            P1=((2.D0*J-1.D0)*Z*P2-(J-1.D0)*P3)/J
11        CONTINUE
          PP=N*(Z*P1-P2)/(Z*Z-1.D0)
          Z1=Z
          Z=Z1-P1/PP
        IF(ABS(Z-Z1).GT.EPS)GO TO 1
        X(I)=XM-XL*Z
        X(N+1-I)=XM+XL*Z
        W(I)=2.D0*XL/((1.-Z*Z)*PP*PP)
        W(N+1-I)=W(I)
12    CONTINUE
      RETURN
      END
************************************************************************
*                                                                      *
*  SUBROTINA QUE RESOLVE O SISTEMA DE EQUAÇÕES LINEARES PELO MÉTODO    *
*                                                                      *
*                    DA ELIMINAÇÃO DE GAUSS                            *
*                                                                      *
************************************************************************
*
      SUBROUTINE SLNPD(ZA,ZB,N)
* ZA = MATRIZ DO SISTEMA
* ZB = ORIGINALMENTE CONTÉM OS COEFICIENTES INDEPENDENTES; DEPOIS PASSA
*      A ARMAZENAR A SOLUÇÃO DO SISTEMA
* N  = NÚMERO DE INCÓGNITAS (IGUAL AO DOBRO DO NÚMERO DE ELEMENTOS DE
*      CONTORNO)
*
      IMPLICIT COMPLEX*16 (Z)
      IMPLICIT REAL*8 (A-H,O-Y)
      COMPLEX*16 ZA(200,200),ZB(200)
*
      TOL=1.D-12
*
      N1=N-1
      DO 100 K=1,N1
      K1=K+1
      ZC=ZA(K,K)
      IF(CDABS(ZC)-TOL)1,1,3
 1    DO 7 J=K1,N
*
* TENTA INTERCALAR LINHAS PARA CONSEGUIR UM COEFICIENTE DIFERENTE DE
* ZERO NA DIAGONAL
*
      IF(CDABS((ZA(J,K)))-TOL)7,7,5
 5    DO 6 L=K,N
      ZC=ZA(K,L)
      ZA(K,L)=ZA(J,L)
 6    ZA(J,L)=ZC
      ZC=ZB(K)
      ZB(K)=ZB(J)
      ZB(J)=ZC
      ZC=ZA(K,K)
      GO TO 3
 7    CONTINUE
      GO TO 8
*
* DIVIDE A LINHA PELO COEFICIENTE DA DIAGONAL
*
 3    ZC=ZA(K,K)
      DO 4 J=K,N
 4    ZA(K,J)=ZA(K,J)/ZC
      ZB(K)=ZB(K)/ZC
*
* ELIMINA AS INCÓGNITAS X(K) DA LINHA I
*
      DO 10 I=K1,N
      ZC=ZA(I,K)
      DO 9 J=K1,N
 9    ZA(I,J)=ZA(I,J)-ZC*ZA(K,J)
 10   ZB(I)=ZB(I)-ZC*ZB(K)
 100  CONTINUE
*
* CALCULA A INCÓGNITA PASSADA
*
      IF(CDABS((ZA(N,N)))-TOL)8,8,101
 101  ZB(N)=ZB(N)/ZA(N,N)
*
* APLICA O PROCESSO DE SUBSTITUIÇÃO RETROATIVA PARA CALCULAR AS
* INCÓGNITAS RESTANTES
*
      DO 200 L=1,N1
      K=N-L
      K1=K+1
      DO 200 J=K1,N
 200  ZB(K)=ZB(K)-ZA(K,J)*ZB(J)
*
* CALCULA O VALOR DO DETERMINANTE
*
      ZD=DCMPLX(1.D0,1.D0)
      DO 250 I=1,N
 250  ZD=ZD*ZA(I,I)
      GO TO 300
 8    WRITE(6,2) K
 2    FORMAT(//' **** SINGULARIDADE NA LINHA',I5)
      ZD=(0.D0,0.D0)
 300  RETURN
      END
************************************************************************
*                                                                      *
*       ESTA SUBROTINA CALCULA OS VALORES DOS DESLOCAMENTOS            *
*                                                                      *
*                        NOS PONTOS INTERNOS                           *
*                                                                      *
************************************************************************
*
      SUBROUTINE INTEREC(CXI,CZI,CX,CZ,ZFI,ZDFI,KODE,ZDSOL,NDIMXZ,NDIMD,
     $NPI)
*
      INCLUDE 'COMMUN_OPT.FOR'
      REAL*8 CX(NDIMXZ),CZ(NDIMXZ),CXI(NPI),CZI(NPI)
      DIMENSION ZFI(NDIMD),ZDFI(NDIMD),ZDSOL(2*NPI)
      DIMENSION KODE(NDIMD)
      COMPLEX*16 ZH1(3,3),ZG1(3,3)      
*
* REARRANJA OS VETORES {ZFI} E {ZDFI} PARA ARMAZENAR TODOS OS VALORES
* DOS DESLOCAMENTOS EM {ZFI} E TODOS OS VALORES DAS  'TRACTIONS' EM 
* {ZDFI}
*
      NN=2*NE
      DO 8 I=1,NN
      IF(KODE(I))5,5,7
 7    ZCH=ZFI(I)
      ZFI(I)=ZDFI(I)
      ZDFI(I)=ZCH
      GO TO 8
 5    ZDFI(I)=ZDFI(I)*ZGE
 8    CONTINUE
*
* CALCULA OS VALORES DOS DESLOCAMENTOS NOS PONTOS INTERNOS
*
      IF(L.EQ.0) GO TO 50
      DO 40 K=1,L
      ZDSOL(2*K-1)=(0.D0,0.D0)
      ZDSOL(2*K)=(0.D0,0.D0)
      DO 30 J=1,NE
      KK=J+1
      CALL EXTIEDC(CXI(K),CZI(K),CX(J),CZ(J),CX(KK),CZ(KK),ZH1,ZG1)
      ZDSOL(2*K-1)=ZDSOL(2*K-1)+ZDFI(2*J-1)*ZG1(1,1)+ZDFI(2*J)*ZG1(1,3)
     $-ZFI(2*J-1)*ZH1(1,1)-ZFI(2*J)*ZH1(1,3)
      ZDSOL(2*K)=ZDSOL(2*K)+ZDFI(2*J-1)*ZG1(3,1)+ZDFI(2*J)*ZG1(3,3)
     $-ZFI(2*J-1)*ZH1(3,1)-ZFI(2*J)*ZH1(3,3)
 30   CONTINUE
 40   CONTINUE     
 50   RETURN
      END      
************************************************************************
*                                                                      *
*        ESTA SUBROTINA IMPRIME OS VALORES DOS DESLOCAMENTOS E         *
*                                                                      *
*                 'TRACTIONS' NOS NÓS DO CONTORNO                      *
*                                                                      *
************************************************************************
*
      SUBROUTINE OUTPTEC(CXM,CZM,ZFI,ZDFI,CXI,CZI,ZDSOL,NDIM,NDIMD,NPI)
*
      INCLUDE 'COMMUN_OPT.FOR'
      REAL*8 CXM(NDIM),CZM(NDIM),CXI(NPI),CZI(NPI)
      DIMENSION ZFI(NDIMD),ZDFI(NDIMD),ZDSOL(2*NPI)
*
      WRITE(IPR,1)
 1    FORMAT(/' ',79('*'))
*
      WRITE(IPR,2) FR
 2    FORMAT(30X,'FREQUENCIA = ', D14.7/)
* 
      WRITE(IPR,100)
 100  FORMAT(//' ',79('*')//1X,'RESULTADOS'//
     $2X,'NOS NO CONTORNO'//
     $6X,'X',12X,'Z',13X,'DESLOC. X',17X,'DESLOC. Z'/)
      DO 10 I=1,NE
 10   WRITE(IPR,200)CXM(I),CZM(I),ZFI(2*I-1),ZFI(2*I)
 200  FORMAT(6(1X,D12.6))
* so para calcular o rendimento (imprime o módulo dos deslocamentos)
      do 15 i=1,ne
 15   write(ipr,150)cdabs(zfi(2*i-1)),cdabs(zfi(2*i))
 150  format(2(1x,d12.6))
* 
      WRITE(IPR,300)
 300  FORMAT(//6X,'X',12X,'Z',13X,'"TRACTIONS"X',14X,'"TRACTIONS"Z'/)
      DO 20 I=1,NE
 20   WRITE(IPR,400)CXM(I),CZM(I),ZDFI(2*I-1),ZDFI(2*I)
 400  FORMAT(6(1X,D12.6))
      IF(L.EQ.0) GO TO 40
      WRITE(IPR,450)
 450  FORMAT(//' ',79('*')//
     $2X,'PONTOS INTERNOS'//
     $6X,'X',12X,'Z',13X,'DESLOC. X',17X,'DESLOC. Z'/)
      DO 30 I=1,L
 30   WRITE(IPR,470)CXI(I),CZI(I),ZDSOL(2*I-1),ZDSOL(2*I)
 470  FORMAT(6(1X,D12.6))  
 40   WRITE(IPR,500)
 500  FORMAT(//' ',79('*'))
      write(ipr,*) fr/0.42d0,cdabs(zfi(100))
      write(8,*) fr/0.42d0,datan(dimag(zfi(100))/dreal(zfi(100)))
      write(9,*) fr/0.42d0,dreal(zfi(100)),dimag(zfi(100))     
      RETURN
      END
*!@#$%^&*
*!@#$%^&*
*
* DAQUI PARA BAIXO É UMA ADAPTAÇÃO DO BECKER QUE JÁ ESTÁ FUNCIONANDO
*
*!@#$%^&*
*!@#$%^&*      
************************************************************************
*                                                                      *
*    ESTA SUBROTINA CALCULA AS MATRIZES [A] E [B] DO PROBLEMA AXI-     *
*                                                                      *
*  SIMÉTRICO ESTÁTICO ATRAVÉS DAS ADAPTAÇÕES FEITAS A PARTIR DO BECKER *
*                                                                      *
************************************************************************
*     
      SUBROUTINE ESTAXI
      INCLUDE 'COMMUN_OPT.FOR'
*
* DEFINE O NÚMERO MÁXIMO DE ELEMENTOS, PONTOS EXTREMOS E NÓS
*
      MAXELE=100
      MAXEXT=101
      MAXNOD=200
*
* DEFINE PI
*
      PI=4.D0*DATAN(1.D0)
*
* ACIONA A ROTINA QUE LÊ O ARQUIVO DE DADOS DE ENTRADA
*
      CALL INPDAT
*
* ACIONA A ROTINA QUE CALCULA AS COORDENADAS NODAIS
*
      CALL NOVA1
*
* ACIONA A ROTINA QUE SELECIONA OS DADOS PARA A INTEGRAÇÃO GAUSSIANA
*
* E INTEGRAIS ELÍPTICAS
*
      CALL NUMDAT      
*
* ACIONA A ROTINA QUE MONTA A MATRIZ SOLUÇÃO
*
      CALL ASSEMB
*
      RETURN
      END
************************************************************************
*                                                                      *
*      ESTA SUBROTINA LÊ E IMPRIME OS DADOS DO ARQUIVO DE ENTRADA      *
*                                                                      *
************************************************************************
*
      SUBROUTINE INPDAT
      INCLUDE 'COMMUN_OPT.FOR'
*
      NELEMS=0
      NEXTRS=0
*
* LÊ OS PARÂMETROS DE ANÁLISE
*
      READ(7,*)NEB,NGAUSS,E,XNU
*
* LÊ AS COORDENADAS DOS PONTOS EXTREMOS DOS ELEMENTOS
*
      DO 1 ICOUNT=1,NEB+1
      READ(7,*)IEXT,XXE,YYE    
      NEXTRS=NEXTRS+1
      XEXT(IEXT)=XXE
      YEXT(IEXT)=YYE
 1    CONTINUE
*
* LÊ OS DADOS DOS ELEMENTOS (QUAIS NÓS PERTENCEM A QUAIS ELEMENTOS)
*
      DO 2 ICOUNT=1,NEB
      READ(7,*)IELEM,NN1
      NELEMS=NELEMS+1
      NODE1(IELEM)=NN1
 2    CONTINUE
*
      RETURN
      END
************************************************************************
*                                                                      *
*           ESTA SUB-ROTINA CALCULA AS COORDENADAS NODAIS              *
*                                                                      *
*                 (OBS. NÃO EXISTE NO BECKER)                          *
*                                                                      *
************************************************************************
*
      SUBROUTINE NOVA1
      INCLUDE 'COMMUN_OPT.FOR'
*
      NNODES=0
      DO 1 NODE=1,NELEMS
      NNODES=NNODES+1
      X(NODE)=(XEXT(NODE)+XEXT(NODE+1))/2.D0
      Y(NODE)=(YEXT(NODE)+YEXT(NODE+1))/2.D0
 1    CONTINUE
      RETURN
      END
************************************************************************
*                                                                      *
*     ESTA SUB-ROTINA CALCULA O JACOBIANO DA TRANSFORMAÇÃO PARA        *
*                                                                      *
*     COORDENADAS LOCAIS [-1,1] E AS COMPONENTES DO VETOR NORMAL       *
*                                                                      *
************************************************************************
*
      SUBROUTINE JACOBI(NODE,NODEE)
      INCLUDE 'COMMUN_OPT.FOR'
*
* CALCULA O JACOBIANO "XJACOB"
*
      AX=(XEXT(NODEE)-XEXT(NODE))/2.D0
      AY=(YEXT(NODEE)-YEXT(NODE))/2.D0
      XJACOB=DSQRT(AX**2+AY**2)
*
* PÁRA A PROGRAMA SE O JACOBIANO FOR ZERO
*
      IF(XJACOB.LT.1.D-10)THEN
      WRITE(6,61)NODE
 61   FORMAT(//78(1H*)//2X,'****ERRO****'/
     $2X,'O JACOBIANO E ZERO NO NO ',I4/
     $,'ISTO PODE TER SIDO CAUSADO POR PONTOS EXTREMOS COINCIDENTES,'
     $,'ELEMENTOS DE COMPRIMENTO IGUAL A ZERO OU'
     $,'NUMERO DE ELEMENTOS QUE NAO EXISTE NA MALHA.'
     $/2X,'***PROGRAMA NAO EXECUTADO***'//78(1H*)//)
      STOP
      ENDIF
*
* CALCULA A NORMAL
*
      XNORM=(YEXT(NODEE)-YEXT(NODE))/(2.D0*XJACOB)
      YNORM=(XEXT(NODE)-XEXT(NODEE))/(2.D0*XJACOB)
      RETURN
      END
************************************************************************
*                                                                      *
*  ESTA SUB-ROTINA ARMAZENA OS COEFICIENTES NECESSÁRIOS NAS INTEGRAIS  *
*                                                                      *
*  ELÍPTICAS E TAMBÉM OS PONTOS (4 A 16) PARA A QUADRATURA GAUSSIANA   *
*                                                                      *
************************************************************************
*
      SUBROUTINE NUMDAT
      INCLUDE 'COMMUN_OPT.FOR'
*
* COEFICIENTES DAS INTEGRAIS ELÍPTICAS
*
      AA1(1)=0.096578619622D0
      AA1(2)=0.031559431627D0
      AA1(3)=0.023761224857D0
      AA1(4)=0.025962888452D0
      AA1(5)=0.0066398011146D0 
      BB1(1)=0.12499929597D0
      BB1(2)=0.070148757782D0
      BB1(3)=0.044983875539D0
      BB1(4)=0.018751660276D0
      BB1(5)=0.0018472341632D0
      CC1(1)=0.44315287472D0
      CC1(2)=0.057566998484D0
      CC1(3)=0.031761145524D0
      CC1(4)=0.030662347457D0
      CC1(5)=0.0076529606032D0
      DD1(1)=0.24999920273D0
      DD1(2)=0.093564907830D0
      DD1(3)=0.054260524448D0
      DD1(4)=0.021836021169D0
      DD1(5)=0.0021247918284D0
*
* DADOS PARA QUATRO PONTOS DE GAUSS
*
      IF(NGAUSS.EQ.4)THEN
      XG(1)=-0.861136311594053D0
      XG(2)=-0.339981043584856D0
      CG(1)=0.347854845137454D0
      CG(2)=0.652145154862546D0
      XGL(1)=0.0414484801993832D0
      XGL(2)=0.245274914320602D0
      XGL(3)=0.556165453560276D0
      XGL(4)=0.848982394532985D0
      CGL(1)=0.383464068145135D0
      CGL(2)=0.386875317774762D0
      CGL(3)=0.190435126950142D0
      CGL(4)=0.0392254871299598D0
      ENDIF
*
* DADOS PARA SEIS PONTOS DE GAUSS
*
      IF(NGAUSS.EQ.6)THEN
      XG(1)=-0.932469514203152D0
      XG(2)=-0.661209386466264D0
      XG(3)=-0.238619186083197D0
      CG(1)=0.171324492379170D0
      CG(2)=0.360761573048139D0
      CG(3)=0.467913934572691D0
      XGL(1)=0.0216340058441169D0
      XGL(2)=0.1295833911549507D0
      XGL(3)=0.314020449914766D0
      XGL(4)=0.538657217351802D0
      XGL(5)=0.756915337377403D0
      XGL(6)=0.922668851372120D0
      CGL(1)=0.238763662578548D0
      CGL(2)=0.308286573273947D0
      CGL(3)=0.2453174265632103D0
      CGL(4)=0.142008756566477D0
      CGL(5)=0.0554546223248863D0
      CGL(6)=0.0101689586929323D0
      ENDIF
*
* DADOS PARA DEZ PONTOS DE GAUSS
*
      IF(NGAUSS.EQ.10)THEN
      XG(1)=-0.973906528517172D0
      XG(2)=-0.865063366688985D0
      XG(3)=-0.679409568299024D0
      XG(4)=-0.433395394129247D0
      XG(5)=-0.148874338981631D0
      CG(1)=0.066671344308688D0
      CG(2)=0.149451349150581D0
      CG(3)=0.219086362515982D0
      CG(4)=0.269266719309996D0
      CG(5)=0.295524224714753D0
      XGL(1)=0.00904263096219965063694662745251D0
      XGL(2)=0.0539712662225006295042012263704D0
      XGL(3)=0.135311824639250774870232111120D0
      XGL(4)=0.247052416287159824222545443293D0
      XGL(5)=0.380212539609332333972341265091D0
      XGL(6)=0.523792317971843201161163824640D0
      XGL(7)=0.665775205516424597222381296904D0
      XGL(8)=0.794190416011966217358509331891D0
      XGL(9)=0.898161091219003538166953162341D0
      XGL(10)=0.968847988718633539391504526904D0
      CGL(1)=0.120955131954570514988582388553D0
      CGL(2)=0.186363542564071870327415761808D0
      CGL(3)=0.195660873277759982710442500258D0
      CGL(4)=0.173577142182906920840382679110D0
      CGL(5)=0.135695672995484201669911621386D0
      CGL(6)=0.0936467585381105259872906483510D0
      CGL(7)=0.0557877273514158740759075889448D0
      CGL(8)=0.0271598108992333311459339153986D0
      CGL(9)=0.00951518260284851499925482488176D0
      CGL(10)=0.00163815763359826325487807130901D0
      ENDIF
*
* DADOS PARA DOZE PONTOS DE GAUSS
*
      IF(NGAUSS.EQ.12)THEN
      XG(1)=-0.981560634246719D0
      XG(2)=-0.904117256370475D0
      XG(3)=-0.769902674194305D0
      XG(4)=-0.587317954286617D0
      XG(5)=-0.367831498998180D0
      XG(6)=-0.125233408511469D0
      CG(1)=0.047175336386512D0
      CG(2)=0.106939325995318D0
      CG(3)=0.160078328543346D0
      CG(4)=0.203167426723066D0
      CG(5)=0.233492536538355D0
      CG(6)=0.249147045813403D0
      XGL(1)=0.00654872227908005878925744960907D0
      XGL(2)=0.0389468095604499591619910280555D0
      XGL(3)=0.0981502631060066288622981979596D0
      XGL(4)=0.181138581590631577353463585261D0
      XGL(5)=0.283220067667372554704481495110D0
      XGL(6)=0.398434435163436643701239367179D0
      XGL(7)=0.519952626792352662726661685334D0
      XGL(8)=0.640510916716106454303577344168D0
      XGL(9)=0.752865012051830578370464647599D0
      XGL(10)=0.850240024162302200670351679815D0
      XGL(11)=0.926749683223914101046774595625D0
      XGL(12)=0.977756129689997479173448469850D0
      CGL(1)=0.0931926914439313244913277977276D0
      CGL(2)=0.149751827576322364171777231022D0
      CGL(3)=0.166557454364593005321875557261D0
      CGL(4)=0.159633559436987651160747851380D0
      CGL(5)=0.138424831864835621067772292761D0
      CGL(6)=0.110016570635721162336976648664D0
      CGL(7)=0.0799618217708289702648952525351D0
      CGL(8)=0.0524069548246417706500833660994D0
      CGL(9)=0.0300710888737611871238229606368D0
      CGL(10)=0.0142492455879982791070136648695D0
      CGL(11)=0.00489992458232176093901640845728D0
      CGL(12)=0.000834029038056903364690968586785D0
      ENDIF
*
* DADOS PARA DEZESSEIS PONTOS DE GAUSS
*
      IF(NGAUSS.EQ.16)THEN
      XG(1)=-0.9894009D0
      XG(2)=-0.9445750D0
      XG(3)=-0.8656312D0
      XG(4)=-0.7554044D0
      XG(5)=-0.6178762D0
      XG(6)=-0.4580168D0
      XG(7)=-0.2816035D0
      XG(8)=-0.09501251D0
      CG(1)=0.02715246D0
      CG(2)=0.06225352D0
      CG(3)=0.09515851D0
      CG(4)=0.1246290D0
      CG(5)=0.1495960D0
      CG(6)=0.1691565D0
      CG(7)=0.1826034D0
      CG(8)=0.1894506D0
      XGL(1)=0.00389783448711591592405360527037D0
      XGL(2)=0.0230289456168732398203176309848D0
      XGL(3)=0.0582803983062404123483532298394D0
      XGL(4)=0.108678365091054036487713613051D0
      XGL(5)=0.172609454909843937760843776232D0
      XGL(6)=0.247937054470578495147671753047D0
      XGL(7)=0.332094549129917155984755859320D0
      XGL(8)=0.422183910581948600115088366745D0
      XGL(9)=0.515082473381462603476277704052D0
      XGL(10)=0.607556120447728724086384921709D0
      XGL(11)=0.696375653228214061156318166581D0
      XGL(12)=0.778432565873265405203868167732D0
      XGL(13)=0.850850269715391083233822761319D0
      XGL(14)=0.911086857222271905418818994060D0
      XGL(15)=0.957025571703542157591520509383D0
      XGL(16)=0.987047800247984476758697436516D0
      CGL(1)=0.0607917100435912328511733871235D0
      CGL(2)=0.102915677517582144387691736210D0
      CGL(3)=0.122355662046009193557547513197D0
      CGL(4)=0.127569246937015988717042209239D0
      CGL(5)=0.123013574600070915423123365137D0
      CGL(6)=0.111847244855485722621848903429D0
      CGL(7)=0.0965963851521243412529681650802D0
      CGL(8)=0.0793566643514731387824416770520D0
      CGL(9)=0.0618504945819652070951360853113D0
      CGL(10)=0.0454352465077266686288299526509D0
      CGL(11)=0.0310989747515818064092528627927D0
      CGL(12)=0.0194597659273608420780860268669D0
      CGL(13)=0.0107762549632055256455393162159D0
      CGL(14)=0.00497254289008764171250524951646D0
      CGL(15)=0.00167820111005119451503546419059D0
      CGL(16)=0.000282353764668436321778085987413D0
      ENDIF
*     
* CALCULA A PARTE SIMÉTRICA DA QUADRATURA GAUSSIANA PADRÃO
*
      N=1+(NGAUSS/2)
      DO 1 I=N,NGAUSS
      XG(I)=-XG(NGAUSS+1-I)
      CG(I)=CG(NGAUSS+1-I)
 1    CONTINUE
      RETURN
      END
************************************************************************
*                                                                      *
*      ESTA SUB-ROTINA MONTA AS MATRIZES [A] E [B] DO SISTEMA          *
*                                                                      *
*                         [A] [U] = [B] [T]                            *
*                                                                      *
************************************************************************
*
      SUBROUTINE ASSEMB
      INCLUDE 'COMMUN_OPT.FOR'
*
* MÓDULO DE CISALHAMENTO
*
      XMU=E/(2.D0*(1.D0+XNU))
*
* DEFINE O NÓ E AS COORDENADAS DO PONTO FONTE (CARREGAMENTO) "NODEP"
*
      DO 2 NODEP=1,NNODES
      XP=X(NODEP)
      YP=Y(NODEP)
*
* ZERA AS MATRIZES [A] E [B]  PARA COMEÇAR UMA NOVA COLUNA
*
      DO 3 NODE=1,NNODES
      A11(NODE)=0.D0
      A12(NODE)=0.D0
      A21(NODE)=0.D0
      A22(NODE)=0.D0
 3    CONTINUE
      DO 8 IELEM=1,NELEMS
      B11(IELEM)=0.D0
      B12(IELEM)=0.D0
      B21(IELEM)=0.D0
      B22(IELEM)=0.D0
 8    CONTINUE
*
* DEFINE O ELEMENTO (NÓ) QUE ESTÁ O PONTO DE CAMPO
*
      DO 4 IELEMQ=1,NELEMS
      NODEQ=NODE1(IELEMQ)
*
* EXECUTA A INTEGRAÇÃO NUMÉRICA
*
      ISELF=0
      IF (NODEP.EQ.NODE1(IELEMQ)) ISELF=1
*
* INTEGRAÇÕES NÃO-SINGULARES
*
      IF(ISELF.EQ.0) CALL NONSIN 
*
* INTEGRAÇÕES SINGULARES - (PARTE NÃO-LOGARÍTMICA)
*
      IF(ISELF.EQ.1) CALL SINGU1
*
* INTEGRAÇÕES SINGULARES - (PARTE LOGARÍTMICA)
*
      IF(ISELF.EQ.1) CALL SINGU2
 4    CONTINUE     
*
* ATÉ AGORA TODOS OS COEFICIENTES DAS MATRIZES [A] E [B] FORAM
*
* CALCULADOS, COM EXCEÇÃO DOS TERMOS DA DIAGONAL DE [A]
*
*
* CALCULA OS TERMOS DA DIAGONAL DA MATRIZ [A]
*
      CALL DIAGAX
*
* ARMAZENA A11,A12,A21,A22,B11,B12,B21 E B22 EM MATRIZES BI-DIMENSIONAIS
*
* PARA INDICAR SUAS POSIÇÕES NA MATRIZ GLOBAL
*
      IROW1=2*NODEP-1
      IROW2=IROW1+1
      DO 7 I=1,NNODES
      ICOL1=2*I-1
      ICOL2=ICOL1+1
      A(IROW1,ICOL1)=A11(I)
      A(IROW1,ICOL2)=A12(I)
      A(IROW2,ICOL1)=A21(I)
      A(IROW2,ICOL2)=A22(I)
      B(IROW1,ICOL1)=B11(I)
      B(IROW1,ICOL2)=B12(I)
      B(IROW2,ICOL1)=B21(I)
      B(IROW2,ICOL2)=B22(I)      
 7    CONTINUE
*      
 2    CONTINUE
      RETURN
      END
************************************************************************
*                                                                      *
*      ESTA SUB-ROTINA INTEGRA OS NÚCLEOS NÃO-SINGULARES USANDO        *
*                                                                      *
*                  QUADRATURA GAUSSIANA PADRÃO                         *
*                                                                      *
************************************************************************
*
      SUBROUTINE NONSIN
      INCLUDE 'COMMUN_OPT.FOR'
*
      NODEQE=NODEQ+1
      CALL JACOBI(NODEQ,NODEQE)
      DO 1 IG=1,NGAUSS
*
* CALCULA AS COORDENADAS DO PONTO DE CAMPO "Q"
*
      AAX=(XEXT(NODEQ+1)-XEXT(NODEQ))/2.D0
      AAY=(YEXT(NODEQ+1)-YEXT(NODEQ))/2.D0
      XM=(XEXT(NODEQ+1)+XEXT(NODEQ))/2.D0
      YM=(YEXT(NODEQ+1)+YEXT(NODEQ))/2.D0
*
      XQ=AAX*XG(IG)+XM
      YQ=AAY*XG(IG)+YM
*
* CALCULA OS NÚCLEOS
*
      CALL KERAXI
      FACTA=2.D0*PI*XJACOB*CG(IG)*XQ
*
* FORMA AS SUB-MATRIZES ASSOCIADAS A ESTE NÓ
*
      A11(NODEQ)=A11(NODEQ)+FACTA*TXX
      A12(NODEQ)=A12(NODEQ)+FACTA*TXY
      A21(NODEQ)=A21(NODEQ)+FACTA*TYX
      A22(NODEQ)=A22(NODEQ)+FACTA*TYY
      B11(IELEMQ)=B11(IELEMQ)+FACTA*UXX
      B12(IELEMQ)=B12(IELEMQ)+FACTA*UXY
      B21(IELEMQ)=B21(IELEMQ)+FACTA*UYX
      B22(IELEMQ)=B22(IELEMQ)+FACTA*UYY
 1    CONTINUE
      RETURN
      END         
************************************************************************
*                                                                      *
*    ESTA SUB-ROTINA EXECUTA A INTEGRAÇÃO SINGULAR, PORÉM A PARTE      *
*                                                                      *
*                          NÃO-LOGARÍTMICA                             *
*                                                                      *
************************************************************************
*
      SUBROUTINE SINGU1
      INCLUDE 'COMMUN_OPT.FOR'
*
* USA QUADRATURA GAUSSIANA PADRÃO NAS PARTES NÃO-LOGARÍTMICAS DAS 
*
* INTEGRAIS
*
      NODEQE=NODEQ+1
      CALL JACOBI(NODEQ,NODEQE)
      DO 1 IG=1,NGAUSS
*
* CALCULA AS COORDENADAS DO PONTO DE CAMPO "Q"
*
      AAX=(XEXT(NODEQ+1)-XEXT(NODEQ))/2.D0
      AAY=(YEXT(NODEQ+1)-YEXT(NODEQ))/2.D0
      XM=(XEXT(NODEQ+1)+XEXT(NODEQ))/2.D0
      YM=(YEXT(NODEQ+1)+YEXT(NODEQ))/2.D0
*
      XQ=AAX*XG(IG)+XM
      YQ=AAY*XG(IG)+YM
*
      FN1=XP-XQ
      FN2=YP-YQ
*
* CALCULA AS PARTES NÃO-LOGARÍTMICAS DOS NÚCLEOS
*
      ILOG=0
      CALL KERAXI
      FACT=2.D0*PI*XJACOB*CG(IG)*XQ
*
* FORMA AS SUB-MATRIZES ASSOCIADAS A ESTE NÓ
*
      A11(NODEQ)=A11(NODEQ)+FACT*TXX
      A12(NODEQ)=A12(NODEQ)+FACT*TXY
      A21(NODEQ)=A21(NODEQ)+FACT*TYX
      A22(NODEQ)=A22(NODEQ)+FACT*TYY
      B11(IELEMQ)=B11(IELEMQ)+FACT*UXX
      B12(IELEMQ)=B12(IELEMQ)+FACT*UXY
      B21(IELEMQ)=B21(IELEMQ)+FACT*UYX
      B22(IELEMQ)=B22(IELEMQ)+FACT*UYY
 1    CONTINUE
      RETURN
      END
************************************************************************
*                                                                      *
*     ESTA SUB-ROTINA EXECUTA A INTEGRAÇÃO SINGULAR LOGARÍTMICA        *
*                                                                      *
************************************************************************
*
      SUBROUTINE SINGU2
      INCLUDE 'COMMUN_OPT.FOR'
*
* USA AS COORDENADAS DA QUADRATURA GAUSSIANA LOGARÍTMICA
* 
      NODEQE=NODEQ+1
      CALL JACOBI(NODEQ,NODEQE)
      DO 1 IG=1,NGAUSS
*
* DEFINIÇÃO DO PRIMEIRO SUB-ELEMENTO (DO PONTO MÉDIO ATÉ O PRIMEIRO
*
*                                     EXTREMO DO ELEMENTO)
*
* CALCULA AS COORDENADAS DO PONTO DE CAMPO "Q"
*
      ISUBEL=1
      XQ=(XEXT(NODEQ)-X(NODEQ))*XGL(IG)+X(NODEQ)
      YQ=(YEXT(NODEQ)-Y(NODEQ))*XGL(IG)+Y(NODEQ)
*
* DEFINIÇÃO DO SEGUNDO SUB-ELEMENTO (DO PONTO MÉDIO ATÉ O SEGUNDO
*
*                                    EXTREMO DO ELEMENTO)
*
* CALCULA AS COORDENADAS DO PONTO DE CAMPO "Q"
*
 99   IF(ISUBEL.EQ.2) THEN
      XQ=(XEXT(NODEQ+1)-X(NODEQ))*XGL(IG)+X(NODEQ)
      YQ=(YEXT(NODEQ+1)-Y(NODEQ))*XGL(IG)+Y(NODEQ)
      ENDIF
*
* CALCULA A PARTE LOGARÍTMICA DAS INTEGRAIS
*
      ILOG=1
      CALL KERAXI
      FACTL=2.D0*PI*XJACOB*CGL(IG)*XQ
*
* FORMA AS SUB-MATRIZES ASSOCIADAS A ESTE NÓ
*
      A11(NODEQ)=A11(NODEQ)+FACTL*TXX
      A12(NODEQ)=A12(NODEQ)+FACTL*TXY
      A21(NODEQ)=A21(NODEQ)+FACTL*TYX
      A22(NODEQ)=A22(NODEQ)+FACTL*TYY
      B11(IELEMQ)=B11(IELEMQ)+FACTL*UXX
      B12(IELEMQ)=B12(IELEMQ)+FACTL*UXY      
      B21(IELEMQ)=B21(IELEMQ)+FACTL*UYX      
      B22(IELEMQ)=B22(IELEMQ)+FACTL*UYY
*
* REPETE OS CÁLCULOS PARA O SEGUNDO SUB-ELEMENTO
*
      ISUBEL=ISUBEL+1
      IF(ISUBEL.EQ.2) GO TO 99
 1    CONTINUE
      RETURN
      END      
************************************************************************
**                                                                    **
**         ESTA SUB-ROTINA CALCULA OS NÚCLEOS AXISIMÉTRICOS           **
**                                                                    **
************************************************************************
*
      SUBROUTINE KERAXI
      INCLUDE 'COMMUN_OPT.FOR'
*      
* CALCULA ALGUNS PARÂMETROS COMUNS
*
      XA=1.D0/(16.D0*PI*PI*XMU*(1.D0-XNU))
      XZZ=(YP-YQ)**2
      XC=DSQRT((XP+XQ)**2+XZZ)
      XD=(XP-XQ)**2+XZZ
      XDC2=XD*XC*XC
      AM=2.D0*DSQRT(XP*XQ)/XC
      XN1=1.D0-2.D0*XNU
      XN2=2.D0*XNU-3.D0
      XN3=3.D0-4.D0*XNU
      X1=2.D0*XP**2+XQ**2+2.D0*XZZ
      X2=2.D0*XP**2+3.D0*XZZ
      X3=XP**2+XQ**2+XZZ
      X4=XP**2-XQ**2+XZZ
      X5=XQ**2-XP**2+XZZ
      X6=2.D0*XP**2-3.D0*XQ**2+4.D0*XZZ
      X7=3.D0*XQ**2+2.D0*XZZ
      X8=XZZ*X3*X4/XDC2
*
* CALCULA AS COMPONENTES DOS NÚCLEOS DE DESLOCAMENTOS
*
      UA1=XA/(XP*XQ*XC)
      UA2=XA*(YP-YQ)/(XP*XC)
      UA3=XA*(YP-YQ)/(XQ*XC)
      UA4=2.D0*XA/XC
*
* SEPARA OS NÚCLEOS DE DESLOCAMENTOS EM PARTES QUE MULTIPLICAM AS
*
* INTEGRAIS ELÍPTICAS (K) E (E)
*
      UXXK=UA1*(XN3*X3+XZZ)
      UXXE=UA1*(-XN3*XC*XC-XZZ*X3/XD)
      UXYK=UA2
      UXYE=UA2*(-X5/XD)
      UYXK=-UA3
      UYXE=UA3*X4/XD
      UYYK=UA4*XN3
      UYYE=UA4*XZZ/XD
*
* CALCULA AS COMPONENTES DO NÚCLEO DE "TRACTIONS"
*
      XA1=XA/(XP*XQ*XQ*XC)
      XA2=(YP-YQ)*XA/(XP*XQ*XC*XD)
      XA3=XA/(XP*XC*XD)
      XA5=(YP-YQ)*XA/(XC*XD)
      XA6=XA/(XQ*XC*XD)
      XA7=2.D0*(YP-YQ)*XA/(XC*XD)
      TK1=XA1*(2.D0*XNU*X1-1.5D0*X2+0.5D0*X8)
      TE1=(XA1/XD)*(-2.D0*XNU*(XP*XP*X6+XZZ*X7+XQ**4)+3.D0*(XP*XP*X4+XZZ
     $*X1)-2.D0*X8*X3)
      TK2=XA2*(XN2*XD+XZZ*X3/(XC*XC))
      TE2=XA2*(3.D0*XZZ-XN2*X3-4.D0*XZZ*X3*X3/XDC2)
      TK3=XA3*(-XN1*XD+XZZ*X5/(XC*XC))
      TE3=XA3*(-XZZ+XN1*X5+8.D0*XZZ*XP*XP*X4/XDC2)
      TK4=TK2
      TE4=TE2
      TK5=XA5*(XD/(XQ*XQ)+2.D0*XZZ/(XC*XC))
      TE5=XA5*(4.D0*(1.+XNU)-X3/(XQ*XQ)-8.D0*XZZ*X3/XDC2)
      TK6=XA6*(-XN1*XD-XZZ*X4/(XC*XC))
      TE6=XA6*(-3.D0*XZZ+XN1*X4+4.D0*XZZ*X3*X4/XDC2)
      TK7=XA7*(-XZZ/(XC*XC))
      TE7=XA7*(XN1+4.D0*XZZ*X3/XDC2)
      TK8=TK6
      TE8=TE6
*
* SEPARA OS NÚCLEOS DE "TRACTIONS" EM PARTES QUE MULTIPLICAM AS
*
* INTEGRAIS ELÍPTICAS (K) E (E)
*
      TXXK=2.D0*XMU*(TK1*XNORM+TK2*YNORM)
      TXXE=2.D0*XMU*(TE1*XNORM+TE2*YNORM)
      TXYK=2.D0*XMU*(TK3*YNORM+TK4*XNORM)
      TXYE=2.D0*XMU*(TE3*YNORM+TE4*XNORM)
      TYXK=2.D0*XMU*(TK5*XNORM+TK6*YNORM)
      TYXE=2.D0*XMU*(TE5*XNORM+TE6*YNORM)
      TYYK=2.D0*XMU*(TK7*YNORM+TK8*XNORM)
      TYYE=2.D0*XMU*(TE7*YNORM+TE8*XNORM)
*
* DEFINE O PARÂMETRO S1 REQUERIDO PARA AS PARTES NÃO LOGARÍTMICAS DAS
*
* INTEGRAIS ELÍPTICAS
*
      IF(ISELF.EQ.1.AND.ILOG.EQ.0) S1=DLOG(XC*XC)-DLOG(FN1*FN1+FN2*FN2)
*
* CALCULA AS INTEGRAIS ELÍPTICAS
*
      CALL ELLIPT
*
* CALCULA TODOS OS NÚCLEOS, MULTIPLICANDO SEUS COMPONENTES PELAS
*
* INTEGRAIS ELÍPTICAS
*
      UXX=UXXK*ELLIPK+UXXE*ELLIPE
      UXY=UXYK*ELLIPK+UXYE*ELLIPE
      UYX=UYXK*ELLIPK+UYXE*ELLIPE
      UYY=UYYK*ELLIPK+UYYE*ELLIPE
      TXX=TXXK*ELLIPK+TXXE*ELLIPE
      TXY=TXYK*ELLIPK+TXYE*ELLIPE
      TYX=TYXK*ELLIPK+TYXE*ELLIPE
      TYY=TYYK*ELLIPK+TYYE*ELLIPE
      RETURN
      END
************************************************************************
*                                                                      *
*    SUB-ROTINA QUE CALCULA AS INTEGRAIS ELÍPTICAS NECESSÁRIAS NOS     *
*                                                                      *
*                      NÚCLEOS AXISIMÉTRICOS                           *
*                                                                      *
************************************************************************
*
      SUBROUTINE ELLIPT
      INCLUDE 'COMMUN_OPT.FOR'
*
* USA OS COEFICIENTES A, B, C e D PARA CALCULAR AS INTEGRAIS ELÍPTICAS
*
      BM=1.D0-AM*AM
      SUMA1=0.D0
      SUMB1=0.D0
      SUMC1=0.D0
      SUMD1=0.D0
      DO 1 I=1,5
      SUMA1=SUMA1+AA1(I)*BM**I
      SUMB1=SUMB1+BB1(I)*BM**I
      SUMC1=SUMC1+CC1(I)*BM**I
      SUMD1=SUMD1+DD1(I)*BM**I
 1    CONTINUE
*
* QUANDO "P" NÃO ESTÁ NO ELEMENTO "IELEMQ"
*
      IF(ISELF.EQ.0) ELLIPK=DLOG(4.D0)+SUMA1+DLOG(1.D0/BM)*(0.5D0+SUMB1)
      IF(ISELF.EQ.0) ELLIPE=1.D0+SUMC1+DLOG(1.D0/BM)*SUMD1
*
* QUANDO "P" ESTÁ NO ELEMENTO "IELEMQ" ; PARTE NÃO LOGARÍTMICA
*
      IF(ISELF.EQ.1.AND.ILOG.EQ.0) ELLIPK=DLOG(4.D0)+SUMA1+S1*(0.5D0
     $+SUMB1)
      IF(ISELF.EQ.1.AND.ILOG.EQ.0) ELLIPE=1.D0+SUMC1+S1*SUMD1
*
* QUANDO "P" ESTÁ NO ELEMENTO "IELEMQ" ; PARTE LOGARÍTMICA
*
      IF(ISELF.EQ.1.AND.ILOG.EQ.1) ELLIPK=1.D0+2.D0*SUMB1
      IF(ISELF.EQ.1.AND.ILOG.EQ.1) ELLIPE=2.D0*SUMD1
      RETURN
      END
************************************************************************
*                                                                      *
*     ESTA SUB-ROTINA CALCULA OS TERMOS DA DIAGONAL DA MATRIZ [A]      *
*                                                                      *
************************************************************************
*
      SUBROUTINE DIAGAX
      INCLUDE 'COMMUN_OPT.FOR'
*
* CALCULA OS TERMOS DIAGONAIS NA DIRECAO Z, USANDO MOVIMENTO DO CORPO
*
* RIGIDO
*
      ARZ=0.D0
      AZZ=0.D0
      DO 1 NODE=1,NNODES
      IF(NODE.EQ.NODEP) GO TO 1
      ARZ=ARZ-A12(NODE)
      AZZ=AZZ-A22(NODE)
 1    CONTINUE
      A12(NODEP)=ARZ
      A22(NODEP)=AZZ
*
* CALCULA OS VETORES BN1 E BN2 QUE SAO USADOS PARA ACUMULAR OS R.H.S.
*
* NECESSARIOS PARA A DIRECAO R
*
      DO 2 IELEM=1,NELEMS
      NODE=NODE1(IELEM)
      NODEE=NODE+1
      CALL JACOBI(NODE,NODEE)
      TR=XNORM
      TZ=0.D0
      BN1(NODEP)=BN1(NODEP)+B11(IELEM)*TR+B12(IELEM)*TZ
      BN2(NODEP)=BN2(NODEP)+B21(IELEM)*TR+B22(IELEM)*TZ
 2    CONTINUE
*
* CALCULA OS TERMOS DIAGONAIS NA DIRECAO R
*
      SUM1=0.D0
      SUM2=0.D0
      FACTR=1.D0-XNU
      FACTZ=-2.D0*XNU
      DO 6 NODE=1,NNODES
      IF(NODE.EQ.NODEP) GO TO 6
      UR=FACTR*X(NODE)/E
      UZ=FACTZ*Y(NODE)/E
      SUM1=SUM1-A11(NODE)*UR-A12(NODE)*UZ
      SUM2=SUM2-A21(NODE)*UR-A22(NODE)*UZ
 6    CONTINUE
      UR=FACTR*X(NODEP)/E
      UZ=FACTZ*Y(NODEP)/E
      ARR=SUM1+BN1(NODEP)-ARZ*UZ
      AZR=SUM2+BN2(NODEP)-AZZ*UZ
*
* COLOCA OS TERMOS DIAGONAIS EM SUAS POSICOES NA MATRIA [A]
*
      A11(NODEP)=(ARR/UR)
      A21(NODEP)=AZR/UR
      RETURN
      END        
*
************************************************************************
*                                                                      *
*    INICIALIZACAO UNICA DOS PONTOS E PESOS DE GAUSS DINAMICOS         *
*                                                                      *
************************************************************************
      SUBROUTINE INIT_GAUSSDYN
      INCLUDE 'COMMUN_OPT.FOR'
*
      CALL GAULEG(-1.D0,1.D0,GPG,WTG,16)
      CALL GAULEG(-1.D0,1.D0,GPT64,WTT64,64)
      CALL GAULEG(-1.D0,1.D0,GPT128,WTT128,128)
*
      DO 10 JJ=1,64
         TETA=(PI/2.D0)*((GPT64(JJ)+1.D0)**2)
         SJAC64(JJ)=PI*(GPT64(JJ)+1.D0)
         COSTET64(JJ)=DCOS(TETA)
         SINTET64(JJ)=DSIN(TETA)
 10   CONTINUE
*
      DO 20 JJ=1,128
         TETA=(PI/2.D0)*((GPT128(JJ)+1.D0)**2)
         SJAC128(JJ)=PI*(GPT128(JJ)+1.D0)
         COSTET128(JJ)=DCOS(TETA)
         SINTET128(JJ)=DSIN(TETA)
 20   CONTINUE
*
      RETURN
      END
