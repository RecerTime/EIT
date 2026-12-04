
#include "CH57x_common.h"
#ifndef  __CH446INC_H__
#define  __CH446INC_H__



// 串口方式的CH446定义
/**** MCU引脚接线 */
#define	CH446_CK  	GPIO_Pin_4
#define	CH446_DAT 	GPIO_Pin_6
#define	CH446_STB  	GPIO_Pin_1
#define	CH446_RST  	GPIO_Pin_3

/***** 硬件接口部分,以下函数可以做成宏，方便调用，本程序为移植方便，以子函数形式提供 */
#define CH446_CK_CLR    		{CH446_CK = 0;}
#define CH446_CK_SET			{CH446_CK = 1;}

#define CH446_DAT_CLR			{CH446_DAT = 0;}
#define CH446_DAT_SET			{CH446_DAT = 1;}

#define CH446_STB_CLR			{CH446_STB = 0;}
#define CH446_STB_SET			{CH446_STB = 1;}

/**** 设置信号线方向 */                           
#define CH446_DAT_OUT			{ }                 //参考程序为51MCU，无须设置，下同

/**** 接口函数声明 */
extern void CH446_Switch_ON( unsigned char addr);		//开关打开
extern void CH446_Switch_OFF( unsigned char addr);		//开关关闭

#define DELAY1US {_nop_();}

#endif
/******************************************endfile****************************/
