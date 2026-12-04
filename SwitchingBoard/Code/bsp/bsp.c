

#include "main.h"
#include "stm32g0xx_hal_gpio.h"
#include "tim.h"
#include "usart.h"
#include "bsp.h"

#include <gpio.h>
#include <stdint.h>
#include <string.h>


//define a rs485 structure variable
rs485_t rs485={0};//allcate memory for the variable
modbus_t modbus1={0};
ch446q_t ch446q = {0};

uint8_t readyupdate = 0;

void rs485_init(rs485_t *obj)
{
	if(obj==&rs485)
	{
		obj->uart= &huart1;//importante!
		obj->dir_port=rs485_dir_GPIO_Port;
		obj->dir_pin=rs485_dir_Pin;
	}
	
	obj->rxcnt=0;
	obj->txcnt=0;
}

//    swith rs485 direction
//    repeat to ensure switch to correct state
void rs485_txen(rs485_t *obj)
{
	
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);//write this line 6 times to ensure enough time for capacitor charge or recharge
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	
}
void rs485_rxen(rs485_t *obj)
{
	
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	
}

//    address initialization
uint8_t modbus_address_init(modbus_t *obj)
{
	uint8_t address = 0;

	address = 8-(HAL_GPIO_ReadPin(obj->add1_port, obj->add1_pin)+
	2 * HAL_GPIO_ReadPin(obj->add2_port, obj->add2_pin)+
	4 * HAL_GPIO_ReadPin(obj->add3_port, obj->add3_pin) + 1);

	return address;

}


void modbus_init(modbus_t *obj)
{
	if(obj==&modbus1)
	{
		obj->add1_port=add1_GPIO_Port;
		obj->add1_pin=add1_Pin;
		obj->add2_port=add2_GPIO_Port;
		obj->add2_pin=add2_Pin;
		obj->add3_port=add3_GPIO_Port;
		obj->add3_pin=add3_Pin;		

		obj->rs485=&rs485;
		rs485_init(obj->rs485);
		HAL_UARTEx_ReceiveToIdle_IT(obj->rs485->uart,obj->rs485->rxbuf,32);
		obj->add=modbus_address_init(obj);
	}
	
	obj->add_rec=0;
	obj->fun=0;
	obj->reg_add=0;
	obj->byte_cnt=0;
	obj->reg_cnt=0;
	obj->reg_data=(uint8_t*)(obj->rs485->rxbuf);
	obj->crc_calc=0;
	obj->crc_rec=0;

}

static void modbus_parse(modbus_t *obj)//only parse for receive data(Big-endian)
{
	obj->add_rec=obj->rs485->rxbuf[0];
	obj->fun=obj->rs485->rxbuf[1];
	obj->reg_add=((uint16_t)obj->rs485->rxbuf[2] << 8) | obj->rs485->rxbuf[3];
	
	if(obj->fun==0x10)
	{
		obj->reg_cnt=((uint16_t)obj->rs485->rxbuf[4] << 8) | obj->rs485->rxbuf[5];
		obj->byte_cnt=obj->rs485->rxbuf[6];
		obj->reg_data=(uint8_t*)(obj->rs485->rxbuf+7);
	}
	if(obj->fun==0x06)
	{
		obj->reg_data=(uint8_t*)(obj->rs485->rxbuf+4);
	}
	
	//obj->crc_rec=__REVSH(obj->rs485->rxbuf[obj->rs485->rxcnt-2]);
	obj->crc_rec=((uint16_t)obj->rs485->rxbuf[obj->rs485->rxcnt - 1] << 8) | obj->rs485->rxbuf[obj->rs485->rxcnt - 2];
}

HAL_StatusTypeDef modbus_handle(modbus_t *obj)
{
	modbus_parse(obj);
	
	if(obj->add!=obj->add_rec)
	{
		return HAL_ERROR;
	}
	
	//crc check
	#define CRC_EN
	#ifdef CRC_EN
	obj->crc_calc=HAL_CRC_Calculate(&hcrc,(const uint32_t*)(obj->rs485->rxbuf),obj->rs485->rxcnt-2);
	if(obj->crc_calc!=obj->crc_rec)
	{
		return HAL_ERROR;
	}
	#endif
	
	switch(obj->fun)
	{
		case 0x06:
			//function
			if((obj->reg_data[0]<<8 | obj->reg_data[1] ) == 0xffff)
			{
				ch446q_reset(&ch446q);
			}
			else
			{
				ch446q_send_op(&ch446q, obj->reg_data[0], obj->reg_data[1], 1); 
			}
			
			rs485_txen(obj->rs485);
			memcpy(obj->rs485->txbuf,obj->rs485->rxbuf,8);
			HAL_UART_Transmit(obj->rs485->uart,obj->rs485->txbuf,8,200);
			rs485_rxen(obj->rs485);
			return HAL_OK;
		
		default:
			return HAL_ERROR;
	}
}

void HAL_UARTEx_RxEventCallback(UART_HandleTypeDef *huart, uint16_t Size)
{
	if (huart == modbus1.rs485->uart)
	{
		if(huart->RxEventType == HAL_UART_RXEVENT_IDLE)
		{
			// Handle idle event
			modbus1.rs485->rxcnt = Size;
			modbus_handle(&modbus1);
			// Prepare for next reception
			HAL_UARTEx_ReceiveToIdle_IT(modbus1.rs485->uart, modbus1.rs485->rxbuf, 32);
		}
	}

	
}

//   ch446q initialization
void ch446q_init(ch446q_t *ch)
{
	ch->rstport = rst_GPIO_Port;
	ch->rstpin = rst_Pin;
	ch->datport = dat_GPIO_Port;
	ch->datpin = dat_Pin;
	ch->clkport = clk_GPIO_Port;
	ch->clkpin = clk_Pin;
	ch->stbport = stb_GPIO_Port;
	ch->stbpin = stb_Pin;

	ch446q_reset(ch);
}

//   ch446q reset
void ch446q_reset(ch446q_t *ch)
{
	HAL_GPIO_WritePin(ch->clkport, ch->clkpin, GPIO_PIN_RESET);
	HAL_usDelay(30);

	HAL_GPIO_WritePin(ch->rstport, ch->rstpin, GPIO_PIN_SET);
	HAL_usDelay(30);
	HAL_GPIO_WritePin(ch->rstport, ch->rstpin, GPIO_PIN_RESET);
	HAL_usDelay(30);
}

/* ---- IO电平控制 ---- */
static inline void ch446q_clk_set(ch446q_t *ch) { HAL_GPIO_WritePin(ch->clkport, ch->clkpin, GPIO_PIN_SET);   }
static inline void ch446q_clk_clr(ch446q_t *ch) { HAL_GPIO_WritePin(ch->clkport, ch->clkpin, GPIO_PIN_RESET); }
static inline void ch446q_dat_set(ch446q_t *ch) { HAL_GPIO_WritePin(ch->datport, ch->datpin, GPIO_PIN_SET);   }
static inline void ch446q_dat_clr(ch446q_t *ch) { HAL_GPIO_WritePin(ch->datport, ch->datpin, GPIO_PIN_RESET); }
static inline void ch446q_stb_set(ch446q_t *ch) { HAL_GPIO_WritePin(ch->stbport, ch->stbpin, GPIO_PIN_SET);   }
static inline void ch446q_stb_clr(ch446q_t *ch) { HAL_GPIO_WritePin(ch->stbport, ch->stbpin, GPIO_PIN_RESET); }

/* ---- 串行发送单条指令 (内部) ----
 * x=X通道(0-15), y=Y通道(0-7), state=1闭合/0断开
 * 地址编码: bits[6:4]=Y通道, bits[3:0]=X通道, MSB先发 */
void ch446q_send_op(ch446q_t *ch, uint8_t x, uint8_t y, uint8_t state)
{
	uint8_t addr = ((y & 0x07) << 4) | (x & 0x0F);

	ch446q_stb_clr(ch);
	ch446q_dat_set(ch);
	ch446q_clk_set(ch);

	for (uint8_t bit = 0; bit < 7; bit++)
	{
		ch446q_clk_clr(ch);
		HAL_usDelay(10);
		if (addr & 0x40) 
		{
			ch446q_dat_set(ch);
		}
		else             
		{
			ch446q_dat_clr(ch);
		}
		HAL_usDelay(10);
		ch446q_clk_set(ch);
		HAL_usDelay(10);
		addr <<= 1;
	}

	if (state) 
	{
		ch446q_dat_set(ch);
	}
	else       
	{
		ch446q_dat_clr(ch);
	}
	HAL_usDelay(10);

	ch446q_stb_set(ch);
	HAL_usDelay(30);
	ch446q_stb_clr(ch);

	HAL_usDelay(100);
}


//  microsecond delay function, 0-65535 us
void HAL_usDelay(uint16_t us)
{
	// direct access register for rapid operation
	htim17.Instance->CNT = 0;
	while (htim17.Instance->CNT < us);
}




