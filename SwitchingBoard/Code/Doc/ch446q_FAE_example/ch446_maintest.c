/*
本程序演示所有功能均在xxxx@0804上实现

演示功能：
1：xxxxxx
2：串口打印
3：

*/

#include <reg52.h>
#include <stdio.h>
#include "CH446INC.H"


void mInitSTDIO(void)
{
	SCON |= 0x50;
	PCON |= 0x80;
	TMOD |= 0x20;
	TH1 = 0xf3;  /* 24MHz晶振, 9600bps */
	TR1 = 1;
	TI = 1;
	printf( "Start \n");
}

void mDelaymS(unsigned char time)
{
	unsigned char i, j, c;	
	for ( i = time; i != 0; i -- ) 
	{
		for ( j = 200; j != 0; j -- ) c += 3;  /* 在24MHz时钟下延时500uS */
		for ( j = 200; j != 0; j -- ) c += 3;  /* 在24MHz时钟下延时500uS */
	}
}

#define UINT16 unsigned short	

main()
{	
	UINT16 i;
	unsigned char len, buf[10]={0};
	unsigned char d;
	
	mDelaymS(10);	
	mInitSTDIO();		//串口调试
	
	CH446_RST = 1;		//复位
	CH446_RST = 1;
	mDelaymS(2);
	CH446_RST = 0;
	CH446_RST = 0;
	CH446_RST = 0;
		
//	CH446_Switch_ON(0x01);	//Y0、X1导通
//	CH446_Switch_ON(0x11);	//Y1、X1导通
//	CH446_Switch_ON(0x23);	//Y2、X3导通
//	CH446_Switch_ON(0x45);	//Y4、X5导通
//	CH446_Switch_ON(0x05);
//	CH446_Switch_ON(0x15);
//	CH446_Switch_ON(0x25);
//	CH446_Switch_ON(0x35);
//	CH446_Switch_ON(0x45);
//	CH446_Switch_ON(0x55);
//	CH446_Switch_ON(0x65);
//	CH446_Switch_ON(0x75);

	while(1)
	{
		if(i>0xff0)	len = 0;
		if(RI)
		{
			RI = 0; i = 0;
			buf[len++] = SBUF;
			if((len==7)&&(buf[0]=='Y')&&(buf[3]=='X'))
			{
				if(buf[6] == 'O')
				{
					d = (buf[2]-0x30)<<4 | ((buf[4]-0x30)*10+(buf[5]-0x30));
					printf("switch on:%02x \n", (UINT16)d);
					CH446_Switch_ON(d);
				}
				else if(buf[6] == 'F')
				{
					d = (buf[2]-0x30)<<4 | ((buf[4]-0x30)*10+(buf[5]-0x30));
					printf("switch off:%02x \n", (UINT16)d);
					CH446_Switch_OFF(d);
				}
				else
				{
					printf("%x %x %x %x \n",(UINT16)buf[2], (UINT16)buf[4], (UINT16)buf[5], (UINT16)buf[6]);
				}
			}
		}
		i++;
	}
}


