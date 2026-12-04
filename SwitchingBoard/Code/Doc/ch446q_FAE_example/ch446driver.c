

#include <reg52.h>
#include <intrins.h>
#include "CH446INC.H"


/**** 内部函数声明 */
static void CH446_Start(void);
static void CH446_Enable(void);
static void CH446_SendAddr(unsigned char addr);

/**
  * Function Name  : CH446_Start()
  * Description    : 初始化
  * Input          : None
  * Return         : None
  */
static void CH446_Start(void)
{ 
	CH446_STB_CLR;
	CH446_DAT_SET;
	CH446_CK_SET;
	DELAY1US;
}

/**
  * Function Name  : CH446_Enable()
  * Description    : 发送I2c停止信号
  * Input          : None
  * Return         : None
  */
static void CH446_Enable(void)
{
	CH446_STB_SET;
	DELAY1US;
	DELAY1US;
	CH446_STB_CLR;
	DELAY1US;
	DELAY1US;
}

/**
  * Function Name  : CH446_SendAddr()
  * Description    : 发送7位地址
  * Input          : 地址
  * Return         : None
  */
static void CH446_SendAddr(unsigned char addr)
{
	unsigned char i;
 
	CH446_DAT_OUT;
	for(i=0; i<7; i++)
	{	
		addr = addr<<1;
		CH446_CK_CLR;					
		if(addr&0x80)	{ CH446_DAT_SET;}
		else			{ CH446_DAT_CLR;}
		DELAY1US;
		CH446_CK_SET;
		DELAY1US;
		DELAY1US;
	}	
}

/**
  * Function Name  : CH446_Switch_ON()
  * Description    : 发送指令
  * Input          : 2Byte
  * Return         : None
  */
void CH446_Switch_ON( unsigned char addr)
{
	CH446_Start();
	CH446_SendAddr(addr);		//发送7位开关地址
	CH446_DAT_SET;
	DELAY1US;
	DELAY1US;
	CH446_Enable();
}

/**
  * Function Name  : CH446_Switch_OFF()
  * Description    : 发送指令
  * Input          : 2Byte
  * Return         : None
  */
void CH446_Switch_OFF( unsigned char addr)
{
	CH446_Start();
	CH446_SendAddr(addr);		//发送7位开关地址
	CH446_DAT_CLR;
	DELAY1US;
	DELAY1US;
	CH446_Enable();
}

